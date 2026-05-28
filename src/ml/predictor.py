"""
LAB益生菌智能筛选系统 v2.0 - 预测模块
Predictor: takes FASTA (+ optional FAA), returns comprehensive probiotic assessment
"""
import os
import pickle
import numpy as np
import pandas as pd
from typing import Dict, Optional, Any

MODEL_DIR = "models/v2"

ANTIBIOTIC_RESISTANCE_GENES = [
    'safety_antibiotic__aphA', 'safety_antibiotic__aphD',
    'safety_antibiotic__catA', 'safety_antibiotic__catB',
    'safety_antibiotic__blaZ', 'safety_antibiotic__mecA',
    'safety_antibiotic__tetM', 'safety_antibiotic__tetL',
    'safety_antibiotic__vanA', 'safety_antibiotic__vanB',
    'safety_antibiotic__ermB', 'safety_antibiotic__ermC',
]

VIRULENCE_GENES = [
    'safety_virulence__odc', 'safety_virulence__cpd',
    'safety_virulence__hyl', 'safety_virulence__ace',
    'safety_virulence__efaA', 'safety_virulence__gelE',
    'safety_virulence__sprE', 'safety_virulence__cylA',
]

CATEGORY_WEIGHTS = {
    'bile_tolerance': 0.15,
    'adhesion': 0.15,
    'bacteriocin': 0.10,
    'eps_production': 0.10,
    'oxidative_stress': 0.10,
    'stress_survival': 0.10,
    'vitamin_production': 0.10,
    'lactose_metabolism': 0.10,
    'cholesterol_reduction': 0.10,
}


def _load_models(model_dir: str = MODEL_DIR):
    """Load trained models, scaler, and feature/label columns."""
    try:
        with open(os.path.join(model_dir, "xgb_models.pkl"), "rb") as f:
            models = pickle.load(f)
        with open(os.path.join(model_dir, "scaler.pkl"), "rb") as f:
            scaler = pickle.load(f)
        with open(os.path.join(model_dir, "feature_cols.pkl"), "rb") as f:
            feature_cols = pickle.load(f)
        with open(os.path.join(model_dir, "label_cols.pkl"), "rb") as f:
            label_cols = pickle.load(f)
        return models, scaler, feature_cols, label_cols
    except FileNotFoundError as e:
        raise FileNotFoundError(
            f"Model files not found in {model_dir}. "
            f"Please train models first. Error: {e}"
        )


def _compute_category_scores(gene_probs: Dict[str, float]) -> Dict[str, float]:
    """Aggregate gene-level probabilities to category-level scores (0-100)."""
    category_genes: Dict[str, list] = {}
    for gene_key, prob in gene_probs.items():
        cat = gene_key.split('__')[0]
        category_genes.setdefault(cat, []).append(prob)

    scores = {}
    for cat, probs in category_genes.items():
        scores[cat] = float(np.mean(probs)) * 100

    return scores


def _safety_assessment(gene_probs: Dict[str, float]) -> Dict[str, Any]:
    """Assess antibiotic resistance and virulence risk."""
    ar_genes_found = {
        g: gene_probs[g] for g in ANTIBIOTIC_RESISTANCE_GENES
        if g in gene_probs and gene_probs[g] > 0.5
    }
    vir_genes_found = {
        g: gene_probs[g] for g in VIRULENCE_GENES
        if g in gene_probs and gene_probs[g] > 0.5
    }

    ar_risk = 'HIGH' if len(ar_genes_found) >= 2 else 'MEDIUM' if len(ar_genes_found) == 1 else 'LOW'
    vir_risk = 'HIGH' if len(vir_genes_found) >= 2 else 'MEDIUM' if len(vir_genes_found) == 1 else 'LOW'

    return {
        'antibiotic_resistance_risk': ar_risk,
        'antibiotic_resistance_genes': ar_genes_found,
        'virulence_risk': vir_risk,
        'virulence_genes': vir_genes_found,
        'overall_safety': 'UNSAFE' if ar_risk == 'HIGH' or vir_risk == 'HIGH' else
                           'CAUTION' if ar_risk == 'MEDIUM' or vir_risk == 'MEDIUM' else 'SAFE',
    }


def _compute_overall_score(
    category_scores: Dict[str, float],
    safety: Dict[str, Any],
) -> float:
    """Compute overall probiotic score (0-100)."""
    weighted_sum = 0.0
    total_weight = 0.0
    for cat, weight in CATEGORY_WEIGHTS.items():
        if cat in category_scores:
            weighted_sum += category_scores[cat] * weight
            total_weight += weight

    base_score = weighted_sum / total_weight if total_weight > 0 else 50.0

    if safety['overall_safety'] == 'UNSAFE':
        base_score *= 0.5
    elif safety['overall_safety'] == 'CAUTION':
        base_score *= 0.8

    return round(min(100.0, max(0.0, base_score)), 1)


def _recommendation_tier(score: float, safety: Dict[str, Any]) -> str:
    """Map overall score to recommendation tier."""
    if safety['overall_safety'] == 'UNSAFE':
        return 'Poor'
    if score >= 75:
        return 'Excellent'
    elif score >= 60:
        return 'Good'
    elif score >= 45:
        return 'Moderate'
    else:
        return 'Poor'


def predict(
    fasta_path: str,
    faa_path: Optional[str] = None,
    model_dir: str = MODEL_DIR,
) -> Dict[str, Any]:
    """
    Predict probiotic functional profile for a genome.

    Parameters
    ----------
    fasta_path : str
        Path to genome FASTA file (required).
    faa_path : str, optional
        Path to protein FASTA file (.faa). If provided, enables full mode.
    model_dir : str
        Directory containing trained model files.

    Returns
    -------
    dict with keys:
        - mode: 'kmer_only' or 'full'
        - gene_predictions: {gene: {'probability': float, 'binary': int}}
        - category_scores: {category: float (0-100)}
        - safety: safety assessment dict
        - overall_score: float (0-100)
        - recommendation: str tier
        - feature_vector_shape: tuple
    """
    from src.ml.feature_engineer import build_feature_vector

    mode = 'full' if (faa_path and os.path.exists(faa_path)) else 'kmer_only'

    X_raw, feature_cols = build_feature_vector(
        fasta_path, faa_path=faa_path,
        feature_cols_path=os.path.join(model_dir, "feature_cols.pkl")
    )

    models, scaler, _, label_cols = _load_models(model_dir)

    X_scaled = scaler.transform(X_raw)

    gene_predictions = {}
    gene_probs = {}
    for label in label_cols:
        if label in models:
            prob = float(models[label].predict_proba(X_scaled)[0, 1])
            binary = int(prob >= 0.5)
            gene_predictions[label] = {'probability': round(prob, 4), 'binary': binary}
            gene_probs[label] = prob

    category_scores = _compute_category_scores(gene_probs)
    safety = _safety_assessment(gene_probs)
    overall_score = _compute_overall_score(category_scores, safety)
    recommendation = _recommendation_tier(overall_score, safety)

    return {
        'mode': mode,
        'gene_predictions': gene_predictions,
        'category_scores': category_scores,
        'safety': safety,
        'overall_score': overall_score,
        'recommendation': recommendation,
        'feature_vector_shape': X_raw.shape,
        'n_genes_predicted': len(gene_predictions),
    }


def predict_batch(
    fasta_paths: list,
    faa_paths: Optional[list] = None,
    model_dir: str = MODEL_DIR,
) -> pd.DataFrame:
    """
    Batch prediction for multiple genomes.

    Parameters
    ----------
    fasta_paths : list of str
        List of FASTA file paths.
    faa_paths : list of str, optional
        List of FAA file paths (same order as fasta_paths).
    model_dir : str
        Directory containing trained model files.

    Returns
    -------
    pd.DataFrame
        One row per genome with overall_score, recommendation, category scores.
    """
    if faa_paths is None:
        faa_paths = [None] * len(fasta_paths)

    rows = []
    for fasta, faa in zip(fasta_paths, faa_paths):
        try:
            result = predict(fasta, faa_path=faa, model_dir=model_dir)
            row = {
                'genome': os.path.basename(fasta),
                'mode': result['mode'],
                'overall_score': result['overall_score'],
                'recommendation': result['recommendation'],
                'safety': result['safety']['overall_safety'],
            }
            row.update({f"cat_{k}": round(v, 1) for k, v in result['category_scores'].items()})
            rows.append(row)
        except Exception as e:
            rows.append({
                'genome': os.path.basename(fasta),
                'mode': 'error',
                'overall_score': None,
                'recommendation': 'Error',
                'safety': 'Unknown',
                'error': str(e),
            })

    df = pd.DataFrame(rows)
    if 'overall_score' in df.columns:
        df = df.sort_values('overall_score', ascending=False)
    return df
