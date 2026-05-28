"""
visualizer.py — ML evaluation visualizations for multi-label functional gene prediction.
"""
import sys
import logging
import pickle
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from typing import Dict, List, Optional

logger = logging.getLogger(__name__)

sys.path.insert(0, str(Path(__file__).parent))
from functional_gene_db import FUNCTIONAL_GENE_DB, LABEL_NAMES, LABEL_DESCRIPTIONS

plt.rcParams['font.family'] = ['DejaVu Sans', 'Arial', 'sans-serif']
plt.rcParams['figure.dpi'] = 150

COLORS = {
    'xgboost': '#2196F3',
    'random_forest': '#4CAF50',
    'neural_net': '#FF9800',
}

SHORT_LABELS = {
    'acid_tolerance': '胃酸耐受',
    'bile_tolerance': '胆盐耐受',
    'adhesion': '肠道黏附',
    'bacteriocin': '抑菌活性',
    'eps_production': 'EPS产量',
    'safety_antibiotic': '耐药风险',
    'safety_virulence': '毒力风险',
    'oxidative_stress': '氧化应激',
    'stress_survival': '冻干存活',
    'vitamin_production': '维生素产生',
    'lactose_metabolism': '乳糖代谢',
    'cholesterol_reduction': '降胆固醇',
}


def plot_multilabel_auc_heatmap(cv_results_path: str, output_path: str):
    """Plot AUC per model per label as heatmap."""
    df = pd.read_csv(cv_results_path)
    pivot = df.pivot_table(values='auc_roc', index='model_type', columns='label')
    label_order = [l for l in LABEL_NAMES if l in pivot.columns]
    pivot = pivot[label_order]
    pivot.columns = [SHORT_LABELS.get(c, c) for c in pivot.columns]
    pivot.index = [t.replace('_', ' ').title() for t in pivot.index]

    fig, ax = plt.subplots(figsize=(14, 4))
    sns.heatmap(pivot, annot=True, fmt='.3f', cmap='RdYlGn',
                vmin=0.5, vmax=1.0, ax=ax,
                linewidths=0.5, linecolor='white',
                cbar_kws={'label': 'AUC-ROC'})
    ax.set_title('多标签功能基因预测 - AUC-ROC 热图', fontsize=14, fontweight='bold', pad=15)
    ax.set_xlabel('功能类别', fontsize=11)
    ax.set_ylabel('模型类型', fontsize=11)
    plt.xticks(rotation=45, ha='right', fontsize=9)
    plt.yticks(rotation=0, fontsize=10)
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()
    logger.info(f"Saved AUC heatmap: {output_path}")


def plot_label_distribution(labels_path: str, output_path: str):
    """Plot distribution of each functional gene category."""
    df = pd.read_csv(labels_path, index_col=0)
    label_cols = [c for c in LABEL_NAMES if c in df.columns]

    fig, axes = plt.subplots(3, 4, figsize=(16, 10))
    axes = axes.flatten()

    for i, col in enumerate(label_cols):
        ax = axes[i]
        n_pos = df[col].sum()
        n_neg = len(df) - n_pos
        is_risk = FUNCTIONAL_GENE_DB[col].get('risk_genes', False)
        color_pos = '#FF5252' if is_risk else '#4CAF50'
        color_neg = '#FFCDD2' if is_risk else '#C8E6C9'

        bars = ax.bar(['存在', '缺失'], [n_pos, n_neg],
                      color=[color_pos, color_neg], edgecolor='white', linewidth=1.5)
        ax.set_title(SHORT_LABELS.get(col, col), fontsize=11, fontweight='bold')
        ax.set_ylabel('菌株数量', fontsize=9)

        for bar, val in zip(bars, [n_pos, n_neg]):
            pct = val / len(df) * 100
            ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1,
                    f'{pct:.1f}%', ha='center', va='bottom', fontsize=9)

        ax.set_ylim(0, len(df) * 1.15)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

    for i in range(len(label_cols), len(axes)):
        axes[i].set_visible(False)

    fig.suptitle(f'功能基因类别分布 (n={len(df)} 菌株)', fontsize=14, fontweight='bold', y=1.02)
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()
    logger.info(f"Saved label distribution: {output_path}")


def plot_genus_functional_profile(labels_path: str, metadata_path: str, output_path: str):
    """Plot heatmap of functional gene presence by genus."""
    labels_df = pd.read_csv(labels_path, index_col=0)
    meta_df = pd.read_csv(metadata_path).set_index('strain_id')

    common_idx = labels_df.index.intersection(meta_df.index)
    labels_df = labels_df.loc[common_idx]
    meta_df = meta_df.loc[common_idx]

    if 'genus' not in meta_df.columns:
        logger.warning("No genus column in metadata")
        return

    combined = labels_df.copy()
    combined['genus'] = meta_df['genus']
    genus_profile = combined.groupby('genus')[LABEL_NAMES].mean()
    genus_profile.columns = [SHORT_LABELS.get(c, c) for c in genus_profile.columns]

    risk_cols = [SHORT_LABELS.get(c, c) for c in LABEL_NAMES
                 if FUNCTIONAL_GENE_DB[c].get('risk_genes', False)]

    fig, ax = plt.subplots(figsize=(14, 6))
    sns.heatmap(genus_profile, annot=True, fmt='.2f', cmap='YlOrRd',
                vmin=0, vmax=1, ax=ax,
                linewidths=0.5, linecolor='white',
                cbar_kws={'label': '基因存在率'})

    for j, col in enumerate(genus_profile.columns):
        if col in risk_cols:
            ax.add_patch(plt.Rectangle((j, 0), 1, len(genus_profile),
                                       fill=False, edgecolor='red', lw=2))

    ax.set_title('各属菌株功能基因存在率热图', fontsize=13, fontweight='bold', pad=15)
    ax.set_xlabel('功能类别', fontsize=11)
    ax.set_ylabel('属 (Genus)', fontsize=11)
    plt.xticks(rotation=45, ha='right', fontsize=10)
    plt.yticks(rotation=0, fontsize=10)
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()
    logger.info(f"Saved genus profile: {output_path}")


def generate_all_visualizations(
    output_dir: str,
    cv_results_path: str,
    labels_path: str,
    features_path: str,
    metadata_path: str,
    model_dir: str,
):
    """Generate all evaluation visualizations."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info("Generating visualizations...")

    if Path(cv_results_path).exists():
        try:
            plot_multilabel_auc_heatmap(
                cv_results_path,
                str(output_dir / "multilabel_auc_heatmap.png")
            )
        except Exception as e:
            logger.error(f"AUC heatmap failed: {e}")

    if Path(labels_path).exists():
        try:
            plot_label_distribution(
                labels_path,
                str(output_dir / "label_distribution.png")
            )
        except Exception as e:
            logger.error(f"Label distribution failed: {e}")

    if Path(labels_path).exists() and Path(metadata_path).exists():
        try:
            plot_genus_functional_profile(
                labels_path, metadata_path,
                str(output_dir / "genus_functional_profile.png")
            )
        except Exception as e:
            logger.error(f"Genus profile failed: {e}")

    logger.info(f"Visualizations saved to {output_dir}")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    generate_all_visualizations(
        output_dir="output/ml_evaluation_v2",
        cv_results_path="training_data/multilabel_cv_results.csv",
        labels_path="training_data/functional_gene_labels.csv",
        features_path="training_data/features_v2.csv",
        metadata_path="training_data/genome_metadata.csv",
        model_dir="models/v2"
    )
