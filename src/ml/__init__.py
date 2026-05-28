"""
ML module for AI-driven probiotic screening.
Implements k-mer feature extraction, XGBoost, 1D-CNN, and multi-task learning.
"""
from .feature_engineer import (
    extract_kmer_features,
    extract_protein_features,
    build_feature_vector,
    FUNCTIONAL_GENES,
)
from .predictor import predict, predict_batch

__all__ = [
    "extract_kmer_features",
    "extract_protein_features",
    "build_feature_vector",
    "FUNCTIONAL_GENES",
    "predict",
    "predict_batch",
]
