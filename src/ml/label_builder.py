"""
label_builder.py — Build functional gene labels from protein annotation files.
"""
import re
import logging
import numpy as np
import pandas as pd
from pathlib import Path
from typing import Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)

import sys
sys.path.insert(0, str(Path(__file__).parent))
from functional_gene_db import FUNCTIONAL_GENE_DB, LABEL_NAMES, N_LABELS


def normalize_keyword(kw: str) -> str:
    """Normalize keyword for matching."""
    return kw.lower().strip()


def get_gene_presence(faa_path: str, gene_keywords: List[str], min_match_len: int = 4) -> bool:
    """Check if any gene from the keyword list is present in a proteome."""
    if not Path(faa_path).exists():
        return False

    norm_keywords = [normalize_keyword(kw) for kw in gene_keywords if len(kw) >= min_match_len]

    try:
        with open(faa_path, 'r') as f:
            for line in f:
                if line.startswith('>'):
                    header = line[1:].lower().strip()
                    for kw in norm_keywords:
                        if kw in header:
                            return True
    except Exception as e:
        logger.warning(f"Error reading {faa_path}: {e}")

    return False


def get_gene_presence_detailed(faa_path: str, category: str) -> Dict[str, bool]:
    """Get presence/absence for each individual gene in a category."""
    if category not in FUNCTIONAL_GENE_DB:
        return {}

    genes = FUNCTIONAL_GENE_DB[category]["genes"]

    if not Path(faa_path).exists():
        return {gene: False for gene in genes}

    headers = []
    try:
        with open(faa_path, 'r') as f:
            for line in f:
                if line.startswith('>'):
                    headers.append(line[1:].lower().strip())
    except Exception as e:
        logger.warning(f"Error reading {faa_path}: {e}")
        return {gene: False for gene in genes}

    result = {}
    for gene_name, synonyms in genes.items():
        norm_synonyms = [normalize_keyword(s) for s in synonyms if len(s) >= 4]
        found = False
        for header in headers:
            for syn in norm_synonyms:
                if syn in header:
                    found = True
                    break
            if found:
                break
        result[gene_name] = found

    return result


def build_functional_gene_labels(
    faa_dir: str,
    accession_list: List[str],
    verbose: bool = True,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Build functional gene label matrix for all genomes.

    Returns
    -------
    Tuple of (label_matrix, detail_matrix)
    """
    faa_dir = Path(faa_dir)
    n = len(accession_list)

    label_data = {cat: [] for cat in LABEL_NAMES}

    all_gene_names = []
    for cat in LABEL_NAMES:
        for gene in FUNCTIONAL_GENE_DB[cat]["genes"]:
            all_gene_names.append(f"{cat}__{gene}")

    detail_data = {gene: [] for gene in all_gene_names}

    for i, accession in enumerate(accession_list):
        if verbose and (i + 1) % 50 == 0:
            logger.info(f"  Processing {i + 1}/{n}: {accession}")

        faa_path = faa_dir / f"{accession}.faa"

        for cat in LABEL_NAMES:
            gene_presence = get_gene_presence_detailed(str(faa_path), cat)
            cat_present = any(gene_presence.values()) if gene_presence else False
            label_data[cat].append(int(cat_present))

            for gene_name in FUNCTIONAL_GENE_DB[cat]["genes"]:
                col = f"{cat}__{gene_name}"
                detail_data[col].append(int(gene_presence.get(gene_name, False)))

    label_df = pd.DataFrame(label_data, index=accession_list)
    label_df.index.name = "accession"

    detail_df = pd.DataFrame(detail_data, index=accession_list)
    detail_df.index.name = "accession"

    return label_df, detail_df


def get_label_statistics(label_df: pd.DataFrame) -> pd.DataFrame:
    """Compute statistics for each label."""
    stats = []
    for col in label_df.columns:
        n_pos = label_df[col].sum()
        n_total = len(label_df)
        pct = n_pos / n_total * 100
        is_risk = FUNCTIONAL_GENE_DB.get(col, {}).get("risk_genes", False)
        stats.append({
            "category": col,
            "n_positive": n_pos,
            "n_total": n_total,
            "positive_rate": pct,
            "is_risk_gene": is_risk,
            "low_prevalence": pct < 10,
            "description": FUNCTIONAL_GENE_DB.get(col, {}).get("description", "")
        })
    return pd.DataFrame(stats)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    FAA_DIR = "/mnt/shared-workspace/lab_faa"
    METADATA_PATH = "training_data/genome_metadata.csv"
    OUTPUT_DIR = Path("training_data")

    df = pd.read_csv(METADATA_PATH)
    accessions = df['accession'].tolist()

    logger.info(f"Building labels for {len(accessions)} genomes...")
    label_df, detail_df = build_functional_gene_labels(FAA_DIR, accessions, verbose=True)

    label_df.to_csv(OUTPUT_DIR / "functional_gene_labels.csv")
    detail_df.to_csv(OUTPUT_DIR / "functional_gene_detail.csv")

    stats = get_label_statistics(label_df)
    print("\nLabel Distribution:")
    print(stats[["category", "n_positive", "positive_rate", "is_risk_gene"]].to_string())
