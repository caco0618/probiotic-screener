"""
LAB益生菌智能筛选系统 v2.0 - 特征工程模块
Feature engineering: k-mer extraction, protein annotation, feature vector building
"""
import os
import re
import pickle
import numpy as np
import pandas as pd
from itertools import product
from typing import Dict, Optional, List, Tuple
import logging

logger = logging.getLogger(__name__)


def _all_kmers(k: int) -> List[str]:
    """Generate all possible k-mers from {A,C,G,T}."""
    return [''.join(p) for p in product('ACGT', repeat=k)]


def extract_kmer_features(fasta_path: str, k: int = 4) -> Dict[str, float]:
    """
    Extract k-mer frequency features from a genome FASTA file.

    Parameters
    ----------
    fasta_path : str
        Path to genome FASTA file (.fna / .fa / .fasta, optionally gzipped).
    k : int
        k-mer length (default 4).

    Returns
    -------
    dict
        Keys: all 4^k k-mer strings + 'gc_percent' + 'genome_size_mb'
        Values: float frequencies / statistics
    """
    import gzip

    opener = gzip.open if fasta_path.endswith('.gz') else open
    seq_parts = []
    with opener(fasta_path, 'rt') as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                continue
            seq_parts.append(line.upper())
    sequence = ''.join(seq_parts)
    total_len = len(sequence)

    if total_len == 0:
        logger.warning(f"No sequence found in {fasta_path}; returning zero features.")
        kmers = _all_kmers(k)
        result = {km: 0.0 for km in kmers}
        result["gc_percent"] = 0.0
        result["genome_size_mb"] = 0.0
        return result

    gc = (sequence.count('G') + sequence.count('C')) / total_len

    kmers = _all_kmers(k)
    kmer_counts = {km: 0 for km in kmers}
    valid_chars = set('ACGT')
    for i in range(total_len - k + 1):
        sub = sequence[i:i + k]
        if all(c in valid_chars for c in sub):
            if sub in kmer_counts:
                kmer_counts[sub] += 1

    total_kmers = sum(kmer_counts.values())
    if total_kmers == 0:
        total_kmers = 1

    features = {km: kmer_counts[km] / total_kmers for km in kmers}
    features['gc_percent'] = gc
    features['genome_size_mb'] = total_len / 1_000_000

    return features


FUNCTIONAL_GENES = {
    'acid_tolerance': [
        'atpA', 'atpB', 'atpD', 'atpE', 'atpF', 'atpG', 'atpH',
        'clpB', 'clpP', 'groEL', 'groES', 'dnaK', 'dnaJ', 'grpE', 'hrcA',
        'gadB', 'gadC', 'arcA', 'arcB', 'arcC', 'arcD',
    ],
    'bile_tolerance': [
        'bsh', 'cbsT1', 'cbsT2', 'mdrL', 'lmrA', 'ompF', 'cfa', 'fabZ',
    ],
    'adhesion': [
        'mub', 'fbp', 'cnb', 'srtA', 'lpxtg', 'spaCBA', 'eftu', 'gapdh',
        'enolase', 'mapA', 'collagen_bp',
    ],
    'bacteriocin': [
        'plnA', 'plnEF', 'plnG', 'plnH', 'plnI', 'plnJ', 'plnK', 'plnL',
        'plnM', 'plnN', 'enterocin', 'bacteriocin_general', 'lys', 'nisin',
    ],
    'eps_production': [
        'gtfA', 'gtfB', 'gtfC', 'cps', 'wzx', 'wzy', 'galU', 'pgm',
        'rfbA', 'rfbB', 'rfbC', 'rfbD',
    ],
    'safety_antibiotic': [
        'aphA', 'aphD', 'catA', 'catB', 'blaZ', 'mecA', 'tetM', 'tetL',
        'vanA', 'vanB', 'ermB', 'ermC',
    ],
    'safety_virulence': [
        'odc', 'cpd', 'hyl', 'ace', 'efaA', 'gelE', 'sprE', 'cylA',
    ],
    'oxidative_stress': [
        'sodA', 'sodB', 'tpx', 'trxB', 'nox', 'npr', 'ahpC', 'ahpF',
        'gshR', 'gpo', 'gshA', 'gshB',
    ],
    'stress_survival': [
        'opuA', 'opuB', 'opuC', 'osmC', 'treA', 'treB', 'treC',
        'hsp20', 'hsp18', 'cspA', 'cspB',
    ],
    'vitamin_production': [
        'folB', 'folC', 'folE', 'folP', 'folK',
        'ribA', 'ribB', 'ribC', 'ribD', 'ribE', 'ribF', 'ribH',
        'cobA', 'cobB', 'cobC',
        'menA', 'menB', 'menC', 'menD', 'menE',
    ],
    'lactose_metabolism': [
        'lacZ', 'lacA', 'lacB', 'lacC', 'lacD', 'lacE', 'lacF', 'lacG',
        'galK', 'galT', 'galE', 'galM', 'galR',
    ],
    'cholesterol_reduction': [
        'bsh_chol', 'nox_chol', 'fabI', 'accA', 'accB', 'accC', 'accD',
        'fabF', 'fabH',
    ],
}

# Aliases for keyword matching: gene_name -> list of additional search terms
# Used when protein headers use descriptive names rather than gene symbols.
GENE_ALIASES: Dict[str, List[str]] = {
    "atpA": ["atp synthase", "atp alpha", "atpase alpha"],
    "atpB": ["atp synthase beta", "atpase beta"],
    "atpD": ["atp synthase delta", "atpase delta"],
    "atpE": ["atp synthase epsilon", "atpase epsilon"],
    "groEL": ["chaperonin", "hsp60", "60 kda chaperonin"],
    "groES": ["chaperonin 10", "hsp10", "10 kda chaperonin"],
    "dnaK": ["hsp70", "heat shock protein 70", "heat shock 70"],
    "dnaJ": ["hsp40", "heat shock protein 40"],
    "clpB": ["clp atpase", "caseinolytic protease b"],
    "clpP": ["caseinolytic protease p", "atp-dependent protease"],
    "bsh": ["bile salt hydrolase", "choloylglycine hydrolase"],
    "baiA": ["bile acid inducible"],
    "cbsT1": ["bile acid transporter"],
    "mub": ["mucus binding", "mucus-binding"],
    "mapA": ["mucus adhesion promoting"],
    "fbpA": ["fibronectin binding"],
    "nisA": ["nisin", "lantibiotic"],
    "nisB": ["nisin biosynthesis"],
    "nisC": ["nisin cyclase"],
    "tetM": ["tetracycline resistance"],
    "ermB": ["erythromycin resistance", "erm methylase"],
    "vanA": ["vancomycin resistance"],
    "katA": ["catalase"],
    "sodA": ["superoxide dismutase", "sod manganese"],
    "trxA": ["thioredoxin"],
    "ahpC": ["alkyl hydroperoxide reductase"],
}


ALL_GENE_NAMES = [
    f"{cat}__{gene}"
    for cat, genes in FUNCTIONAL_GENES.items()
    for gene in genes
]


def extract_protein_features(faa_path: str) -> Dict[str, int]:
    """
    Extract functional gene presence/absence from a protein FASTA (.faa) file.

    Uses keyword matching on protein headers (gene symbols + aliases).
    Returns a binary dict for each of the 214 functional genes.

    Parameters
    ----------
    faa_path : str
        Path to protein FASTA file (.faa, optionally gzipped).

    Returns
    -------
    dict
        Keys: 'category__gene' strings (214 total)
        Values: 1 (present) or 0 (absent)
    """
    import gzip

    opener = gzip.open if faa_path.endswith('.gz') else open
    headers = []
    with opener(faa_path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                headers.append(line[1:].lower())

    header_text = ' '.join(headers)

    result = {}
    for cat, genes in FUNCTIONAL_GENES.items():
        for gene in genes:
            key = f"{cat}__{gene}"
            # Primary match: gene symbol
            pattern = r'\b' + re.escape(gene.lower()) + r'\b'
            found = bool(re.search(pattern, header_text))
            # Alias match: descriptive terms
            if not found and gene in GENE_ALIASES:
                for alias in GENE_ALIASES[gene]:
                    if alias.lower() in header_text:
                        found = True
                        break
            result[key] = 1 if found else 0

    return result


def build_feature_vector(
    fasta_path: str,
    faa_path: Optional[str] = None,
    feature_cols_path: str = "models/v2/feature_cols.pkl",
) -> Tuple[np.ndarray, List[str]]:
    """
    Build a feature vector that matches the training feature order.

    Parameters
    ----------
    fasta_path : str
        Path to genome FASTA file.
    faa_path : str, optional
        Path to protein FASTA file. If None, protein features are set to 0.
    feature_cols_path : str
        Path to the pickled list of training feature column names.

    Returns
    -------
    (np.ndarray, list)
        Feature vector of shape (1, n_features) and the feature column names.
    """
    with open(feature_cols_path, 'rb') as f:
        feature_cols = pickle.load(f)

    kmer_feats = extract_kmer_features(fasta_path, k=4)

    prot_feats: Dict[str, int] = {}
    if faa_path is not None and os.path.exists(faa_path):
        prot_feats = extract_protein_features(faa_path)

    combined: Dict[str, float] = {}
    combined.update(kmer_feats)
    combined.update(prot_feats)

    vec = np.array([combined.get(col, 0.0) for col in feature_cols], dtype=float)
    return vec.reshape(1, -1), feature_cols