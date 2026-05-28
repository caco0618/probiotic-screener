"""
validators.py — 数据校验模块
新增：数值范围校验 validate_value_ranges()
"""
from __future__ import annotations
import logging
from typing import Dict, List, Tuple

import pandas as pd

logger = logging.getLogger(__name__)

REQUIRED_COLUMNS: Dict[str, List[str]] = {
    "metadata": ["strain_id", "species", "source", "sample_type", "preservation_id"],
    "genome": [
        "strain_id",
        "genome_size_bp",
        "gc_content",
        "ani_identity",
        "bsh_gene_count",
        "eps_cluster_present",
        "bacteriocin_cluster_count",
        "adhesion_gene_count",
        "stress_response_gene_count",
    ],
    "safety": [
        "strain_id",
        "amr_gene_count",
        "mobile_amr_gene_count",
        "virulence_gene_count",
        "hemolysis_result",
        "biogenic_amine_risk",
        "plasmid_risk_level",
    ],
    "phenotype": [
        "strain_id",
        "acid_survival_rate",
        "bile_survival_rate",
        "adhesion_rate",
        "antagonism_score",
        "bsh_activity",
        "eps_yield",
        "freeze_dry_survival_rate",
    ],
}

# (min, max) 合理范围，超出则警告（不报错，允许特殊情况）
VALUE_RANGES: Dict[str, Tuple[float, float]] = {
    "gc_content": (20.0, 80.0),
    "ani_identity": (70.0, 100.0),
    "acid_survival_rate": (0.0, 100.0),
    "bile_survival_rate": (0.0, 100.0),
    "adhesion_rate": (0.0, 100.0),
    "antagonism_score": (0.0, 100.0),
    "bsh_activity": (0.0, 100.0),
    "eps_yield": (0.0, 100.0),
    "freeze_dry_survival_rate": (0.0, 100.0),
    "amr_gene_count": (0.0, 500.0),
    "mobile_amr_gene_count": (0.0, 100.0),
    "virulence_gene_count": (0.0, 500.0),
    "genome_size_bp": (500_000, 10_000_000),
}


def validate_columns(df: pd.DataFrame, required_columns: List[str], table_name: str) -> None:
    missing = [c for c in required_columns if c not in df.columns]
    if missing:
        raise ValueError(f"[{table_name}] 缺少必需列: {missing}")


def validate_unique_key(df: pd.DataFrame, key: str, table_name: str) -> None:
    duplicated = df[df.duplicated(subset=[key], keep=False)]
    if not duplicated.empty:
        dup_keys = duplicated[key].tolist()
        raise ValueError(f"[{table_name}] 主键 '{key}' 存在重复值: {dup_keys}")


def validate_value_ranges(df: pd.DataFrame, table_name: str) -> None:
    """对数值列进行范围检查，超出合理范围时发出警告（不中断流程）。"""
    for col, (lo, hi) in VALUE_RANGES.items():
        if col not in df.columns:
            continue
        series = pd.to_numeric(df[col], errors="coerce")
        out_of_range = df.loc[series.notna() & ((series < lo) | (series > hi)), "strain_id"].tolist()
        if out_of_range:
            logger.warning(
                "[%s] 列 '%s' 中以下菌株值超出合理范围 [%.1f, %.1f]: %s",
                table_name, col, lo, hi, out_of_range,
            )
