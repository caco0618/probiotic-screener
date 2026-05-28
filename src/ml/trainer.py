"""
LAB益生菌智能筛选系统 v2.0 - 训练模块
Trainer: gene-level XGBoost, category models, evaluation, second-layer training
"""
import os
import pickle
import numpy as np
import pandas as pd
from typing import Dict, Optional, Any, List

from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, f1_score, average_precision_score
import xgboost as xgb


def train_gene_level_models(
    X: pd.DataFrame,
    Y: pd.DataFrame,
    output_dir: str,
    min_positives: int = 5,
    cv_folds: int = 5,
    verbose: bool = True,
) -> Dict[str, Any]:
    """Train one XGBoost classifier per gene label with cross-validation."""
    os.makedirs(output_dir, exist_ok=True)

    scaler = StandardScaler()
    X_arr = X.values.astype(float)
    X_scaled = scaler.fit_transform(X_arr)

    models = {}
    results = {}

    for label in Y.columns:
        y = Y[label].values
        n_pos = int(y.sum())
        if n_pos < min_positives:
            if verbose:
                print(f"  Skipping {label}: only {n_pos} positives")
            continue

        clf = xgb.XGBClassifier(
            n_estimators=200, max_depth=4, learning_rate=0.05,
            subsample=0.8, colsample_bytree=0.8,
            scale_pos_weight=(y == 0).sum() / max(n_pos, 1),
            eval_metric='logloss', random_state=42, verbosity=0,
        )

        cv = StratifiedKFold(n_splits=cv_folds, shuffle=True, random_state=42)
        auc_scores = cross_val_score(clf, X_scaled, y, cv=cv, scoring='roc_auc')
        f1_scores = cross_val_score(clf, X_scaled, y, cv=cv, scoring='f1')

        clf.fit(X_scaled, y)
        models[label] = clf

        results[label] = {
            'auc_mean': float(auc_scores.mean()),
            'auc_std': float(auc_scores.std()),
            'f1_mean': float(f1_scores.mean()),
            'f1_std': float(f1_scores.std()),
            'n_positive': n_pos,
            'positive_rate': float(y.mean()),
        }

        if verbose:
            print(f"  {label}: AUC={auc_scores.mean():.3f}±{auc_scores.std():.3f}, "
                  f"F1={f1_scores.mean():.3f}")

    results_df = pd.DataFrame(results).T

    with open(os.path.join(output_dir, "xgb_models.pkl"), "wb") as f:
        pickle.dump(models, f)
    with open(os.path.join(output_dir, "scaler.pkl"), "wb") as f:
        pickle.dump(scaler, f)
    with open(os.path.join(output_dir, "feature_cols.pkl"), "wb") as f:
        pickle.dump(list(X.columns), f)
    with open(os.path.join(output_dir, "label_cols.pkl"), "wb") as f:
        pickle.dump(list(models.keys()), f)

    results_df.to_csv(os.path.join(output_dir, "cv_results.csv"))

    if verbose:
        print(f"\nTrained {len(models)} models")
        print(f"Mean AUC: {results_df['auc_mean'].mean():.3f}")
        print(f"Mean F1: {results_df['f1_mean'].mean():.3f}")

    return {
        'models': models,
        'scaler': scaler,
        'results_df': results_df,
        'feature_cols': list(X.columns),
        'label_cols': list(models.keys()),
    }


def train_category_models(
    X: pd.DataFrame,
    Y_cat: pd.DataFrame,
    output_dir: str,
    cv_folds: int = 5,
    verbose: bool = True,
) -> Dict[str, Any]:
    """Train XGBoost classifiers for category-level binary labels."""
    os.makedirs(output_dir, exist_ok=True)

    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X.values.astype(float))

    models = {}
    results = {}

    for label in Y_cat.columns:
        y = Y_cat[label].values
        if y.var() == 0:
            if verbose:
                print(f"  Skipping {label}: no variance")
            continue

        n_pos = int(y.sum())
        clf = xgb.XGBClassifier(
            n_estimators=200, max_depth=4, learning_rate=0.05,
            subsample=0.8, colsample_bytree=0.8,
            scale_pos_weight=(y == 0).sum() / max(n_pos, 1),
            eval_metric='logloss', random_state=42, verbosity=0,
        )

        cv = StratifiedKFold(n_splits=cv_folds, shuffle=True, random_state=42)
        auc_scores = cross_val_score(clf, X_scaled, y, cv=cv, scoring='roc_auc')
        f1_scores = cross_val_score(clf, X_scaled, y, cv=cv, scoring='f1')

        clf.fit(X_scaled, y)
        models[label] = clf

        results[label] = {
            'auc_mean': float(auc_scores.mean()),
            'auc_std': float(auc_scores.std()),
            'f1_mean': float(f1_scores.mean()),
            'f1_std': float(f1_scores.std()),
            'n_positive': n_pos,
        }

        if verbose:
            print(f"  {label}: AUC={auc_scores.mean():.3f}, F1={f1_scores.mean():.3f}")

    results_df = pd.DataFrame(results).T

    with open(os.path.join(output_dir, "category_models.pkl"), "wb") as f:
        pickle.dump(models, f)
    with open(os.path.join(output_dir, "category_scaler.pkl"), "wb") as f:
        pickle.dump(scaler, f)

    results_df.to_csv(os.path.join(output_dir, "category_cv_results.csv"))

    return {'models': models, 'scaler': scaler, 'results_df': results_df}


def evaluate_models(
    models: Dict,
    X: pd.DataFrame,
    Y: pd.DataFrame,
    scaler: Optional[StandardScaler] = None,
    cv: int = 5,
) -> Dict[str, Any]:
    """Evaluate trained models with cross-validation."""
    X_arr = X.values.astype(float)
    if scaler is not None:
        X_arr = scaler.transform(X_arr)

    per_label = {}
    for label, clf in models.items():
        if label not in Y.columns:
            continue
        y = Y[label].values
        if y.var() == 0:
            continue

        cv_obj = StratifiedKFold(n_splits=cv, shuffle=True, random_state=42)
        auc = cross_val_score(clf, X_arr, y, cv=cv_obj, scoring='roc_auc')
        f1 = cross_val_score(clf, X_arr, y, cv=cv_obj, scoring='f1')
        ap = cross_val_score(clf, X_arr, y, cv=cv_obj, scoring='average_precision')

        per_label[label] = {
            'auc_mean': float(auc.mean()),
            'auc_std': float(auc.std()),
            'f1_mean': float(f1.mean()),
            'f1_std': float(f1.std()),
            'ap_mean': float(ap.mean()),
        }

    results_df = pd.DataFrame(per_label).T

    return {
        'per_label': per_label,
        'results_df': results_df,
        'aggregate': {
            'mean_auc': float(results_df['auc_mean'].mean()),
            'mean_f1': float(results_df['f1_mean'].mean()),
            'mean_ap': float(results_df['ap_mean'].mean()),
            'n_labels': len(per_label),
            'n_labels_auc_above_07': int((results_df['auc_mean'] >= 0.7).sum()),
        },
    }


def retrain_with_user_data(
    user_phenotype_csv: str,
    genome_dir: str,
    output_dir: str,
    base_model_dir: str = "models/v2",
    min_strains: int = 30,
    verbose: bool = True,
) -> Dict[str, Any]:
    """Second-layer training: map functional gene presence → experimental phenotype."""
    from sklearn.linear_model import Ridge, LogisticRegression
    from sklearn.model_selection import cross_val_score
    from src.ml.predictor import predict

    os.makedirs(output_dir, exist_ok=True)

    pheno_df = pd.read_csv(user_phenotype_csv, index_col=0)
    if verbose:
        print(f"Loaded phenotype data: {pheno_df.shape}")

    if len(pheno_df) < min_strains:
        raise ValueError(
            f"Need at least {min_strains} strains, got {len(pheno_df)}. "
            f"Please provide more experimental data."
        )

    prediction_rows = []
    valid_ids = []

    for genome_id in pheno_df.index:
        fasta_candidates = [
            os.path.join(genome_dir, f"{genome_id}.fna"),
            os.path.join(genome_dir, f"{genome_id}.fa"),
            os.path.join(genome_dir, f"{genome_id}.fasta"),
            os.path.join(genome_dir, f"{genome_id}.fna.gz"),
        ]
        fasta_path = next((p for p in fasta_candidates if os.path.exists(p)), None)

        if fasta_path is None:
            if verbose:
                print(f"  Warning: FASTA not found for {genome_id}, skipping")
            continue

        try:
            result = predict(fasta_path, model_dir=base_model_dir)
            gene_probs = {k: v['probability'] for k, v in result['gene_predictions'].items()}
            prediction_rows.append(gene_probs)
            valid_ids.append(genome_id)
        except Exception as e:
            if verbose:
                print(f"  Warning: prediction failed for {genome_id}: {e}")

    if len(valid_ids) < min_strains:
        raise ValueError(
            f"Only {len(valid_ids)} genomes successfully processed. "
            f"Need at least {min_strains}."
        )

    X_second = pd.DataFrame(prediction_rows, index=valid_ids).fillna(0)
    Y_second = pheno_df.loc[valid_ids]

    if verbose:
        print(f"Second-layer training data: X={X_second.shape}, Y={Y_second.shape}")

    second_models = {}
    second_results = {}

    for col in Y_second.columns:
        y = Y_second[col].values
        if pd.isna(y).any():
            mask = ~pd.isna(y)
            y_clean = y[mask]
            X_clean = X_second.values[mask]
        else:
            y_clean = y
            X_clean = X_second.values

        unique_vals = np.unique(y_clean)
        is_binary = len(unique_vals) <= 2

        if is_binary:
            model = LogisticRegression(C=1.0, random_state=42, max_iter=1000)
            scoring = 'roc_auc'
        else:
            model = Ridge(alpha=1.0)
            scoring = 'r2'

        cv_scores = cross_val_score(model, X_clean, y_clean, cv=5, scoring=scoring)
        model.fit(X_clean, y_clean)

        second_models[col] = model
        second_results[col] = {
            'score_mean': float(cv_scores.mean()),
            'score_std': float(cv_scores.std()),
            'metric': scoring,
            'n_samples': len(y_clean),
            'model_type': 'classification' if is_binary else 'regression',
        }

        if verbose:
            print(f"  {col}: {scoring}={cv_scores.mean():.3f}±{cv_scores.std():.3f}")

    with open(os.path.join(output_dir, "second_layer_models.pkl"), "wb") as f:
        pickle.dump(second_models, f)

    results_df = pd.DataFrame(second_results).T
    results_df.to_csv(os.path.join(output_dir, "second_layer_results.csv"))

    if verbose:
        print(f"\nSecond-layer training complete: {len(second_models)} phenotype models")

    return {
        'models': second_models,
        'results_df': results_df,
        'n_strains': len(valid_ids),
        'phenotype_cols': list(second_models.keys()),
    }
