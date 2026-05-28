"""
second_layer_trainer.py — Second-layer phenotype regression trainer.

When users have ≥30 strains with both genome sequences AND experimental
phenotype measurements, this module trains regression models that map:
    functional gene presence/absence → actual phenotype values
"""
import sys
import logging
import pickle
import json
import numpy as np
import pandas as pd
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Any

logger = logging.getLogger(__name__)

from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge, ElasticNet
from sklearn.model_selection import cross_val_score, KFold
from sklearn.metrics import r2_score, mean_absolute_error
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).parent))
from functional_gene_db import LABEL_NAMES, FUNCTIONAL_GENE_DB
from label_builder import build_functional_gene_labels


PHENOTYPE_COLUMNS = [
    "acid_survival_rate_ph2_3h (%)",
    "acid_survival_rate_ph3_3h (%)",
    "bile_survival_rate_0.3pct_24h (%)",
    "bile_survival_rate_1pct_24h (%)",
    "adhesion_rate_caco2 (%)",
    "adhesion_rate_hct116 (%)",
    "antagonism_zone_ecoli_mm",
    "antagonism_zone_salmonella_mm",
    "antagonism_zone_listeria_mm",
    "eps_yield_g_per_L",
    "freeze_dry_survival_rate (%)",
    "antioxidant_dpph (%)",
    "cholesterol_reduction (%)",
]

MIN_SAMPLES = 30


def check_data_sufficiency(user_data_path: str) -> Dict:
    """Check if user data has sufficient samples for second-layer training."""
    try:
        df = pd.read_csv(user_data_path)
    except Exception as e:
        return {'error': str(e), 'sufficient': False}

    n_total = len(df)
    results = {
        'n_total': n_total,
        'sufficient_overall': n_total >= MIN_SAMPLES,
        'phenotypes': {}
    }

    for col in PHENOTYPE_COLUMNS:
        if col in df.columns:
            n_valid = df[col].notna().sum()
            results['phenotypes'][col] = {
                'n_valid': int(n_valid),
                'sufficient': n_valid >= MIN_SAMPLES,
                'coverage': n_valid / n_total if n_total > 0 else 0
            }

    if 'genome_fasta_path' in df.columns:
        n_fasta = df['genome_fasta_path'].apply(
            lambda x: Path(str(x)).exists() if pd.notna(x) else False
        ).sum()
        results['n_fasta_available'] = int(n_fasta)

    return results


def train_phenotype_regressor(
    functional_gene_matrix: np.ndarray,
    phenotype_values: np.ndarray,
    phenotype_name: str,
    cv_folds: int = 5,
) -> Tuple[Any, Dict]:
    """Train regression model: functional gene presence → phenotype value."""
    valid_mask = ~np.isnan(phenotype_values)
    X = functional_gene_matrix[valid_mask]
    y = phenotype_values[valid_mask]

    n_samples = len(y)
    if n_samples < MIN_SAMPLES:
        logger.warning(f"Insufficient samples for {phenotype_name}: {n_samples} < {MIN_SAMPLES}")
        return None, {'error': f'Insufficient samples: {n_samples}'}

    models = {
        'gradient_boosting': GradientBoostingRegressor(
            n_estimators=100, max_depth=3, learning_rate=0.1, random_state=42
        ),
        'random_forest': RandomForestRegressor(
            n_estimators=200, random_state=42, n_jobs=-1
        ),
        'ridge': Ridge(alpha=1.0),
        'elastic_net': ElasticNet(alpha=0.1, l1_ratio=0.5, random_state=42),
    }

    cv = KFold(n_splits=min(cv_folds, n_samples // 5), shuffle=True, random_state=42)

    best_model = None
    best_r2 = -np.inf
    best_model_name = None
    all_results = {}

    for model_name, model in models.items():
        try:
            r2_scores = cross_val_score(model, X, y, cv=cv, scoring='r2')
            mae_scores = -cross_val_score(model, X, y, cv=cv,
                                          scoring='neg_mean_absolute_error')

            mean_r2 = r2_scores.mean()
            all_results[model_name] = {
                'r2': float(mean_r2),
                'r2_std': float(r2_scores.std()),
                'mae': float(mae_scores.mean()),
                'mae_std': float(mae_scores.std()),
            }

            if mean_r2 > best_r2:
                best_r2 = mean_r2
                best_model = model
                best_model_name = model_name
        except Exception as e:
            logger.warning(f"  {model_name} failed: {e}")

    if best_model is None:
        return None, {'error': 'All models failed'}

    best_model.fit(X, y)

    results = {
        'phenotype': phenotype_name,
        'n_samples': n_samples,
        'best_model': best_model_name,
        'best_r2': best_r2,
        'all_models': all_results,
        'y_mean': float(y.mean()),
        'y_std': float(y.std()),
        'y_min': float(y.min()),
        'y_max': float(y.max()),
    }

    return best_model, results


def predict_phenotype_values(
    functional_gene_matrix: np.ndarray,
    models: Dict,
    phenotype_names: List[str],
) -> pd.DataFrame:
    """Predict continuous phenotype values from functional gene matrix."""
    predictions = {}

    for phenotype in phenotype_names:
        if phenotype in models and models[phenotype] is not None:
            try:
                pred = models[phenotype].predict(functional_gene_matrix)
                predictions[phenotype] = pred
            except Exception as e:
                logger.warning(f"Prediction failed for {phenotype}: {e}")
                predictions[phenotype] = np.full(len(functional_gene_matrix), np.nan)
        else:
            predictions[phenotype] = np.full(len(functional_gene_matrix), np.nan)

    return pd.DataFrame(predictions)


def run_second_layer_training(
    user_data_path: str,
    faa_dir: str,
    output_dir: str,
) -> Dict:
    """Run complete second-layer training pipeline."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    sufficiency = check_data_sufficiency(user_data_path)
    logger.info(f"Data sufficiency check: {sufficiency['n_total']} total samples")

    if not sufficiency['sufficient_overall']:
        return {
            'success': False,
            'error': f"Insufficient data: {sufficiency['n_total']} samples (need ≥{MIN_SAMPLES})",
            'sufficiency': sufficiency
        }

    df = pd.read_csv(user_data_path)
    accessions = df['genome_accession'].tolist()

    logger.info("Building functional gene labels...")
    label_df, _ = build_functional_gene_labels(faa_dir, accessions)

    df = df.set_index('genome_accession')
    common_idx = df.index.intersection(label_df.index)
    df = df.loc[common_idx]
    label_df = label_df.loc[common_idx]

    X = label_df[LABEL_NAMES].values.astype(float)

    trained_models = {}
    all_results = []

    for phenotype_col in PHENOTYPE_COLUMNS:
        if phenotype_col not in df.columns:
            continue

        y = df[phenotype_col].values.astype(float)
        n_valid = (~np.isnan(y)).sum()

        if n_valid < MIN_SAMPLES:
            logger.info(f"  Skipping {phenotype_col}: only {n_valid} valid samples")
            continue

        logger.info(f"  Training regressor for {phenotype_col} ({n_valid} samples)")
        model, results = train_phenotype_regressor(X, y, phenotype_col)

        if model is not None:
            trained_models[phenotype_col] = model
            all_results.append(results)

            model_path = output_dir / f"regressor_{phenotype_col.replace(' ', '_').replace('/', '_')}.pkl"
            with open(model_path, 'wb') as f:
                pickle.dump(model, f)

    results_df = pd.DataFrame([{
        'phenotype': r['phenotype'],
        'n_samples': r['n_samples'],
        'best_model': r['best_model'],
        'r2': r['best_r2'],
    } for r in all_results])

    results_df.to_csv(output_dir / "second_layer_results.csv", index=False)

    metadata = {
        'n_samples': len(df),
        'n_phenotypes_trained': len(trained_models),
        'phenotypes': list(trained_models.keys()),
        'label_names': LABEL_NAMES,
    }
    with open(output_dir / "second_layer_metadata.json", 'w') as f:
        json.dump(metadata, f, indent=2)

    logger.info(f"\nSecond-layer training complete: {len(trained_models)} phenotype regressors")

    return {
        'success': True,
        'n_models': len(trained_models),
        'results': results_df.to_dict('records'),
        'sufficiency': sufficiency
    }


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    template_path = "data/user_phenotype_data/phenotype_data_example.csv"
    if Path(template_path).exists():
        result = check_data_sufficiency(template_path)
        print(f"Sufficiency check: {result}")
