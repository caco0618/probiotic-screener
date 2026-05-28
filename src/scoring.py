"""
scoring.py — 六维度综合评分模块

评分框架（基于乳酸菌筛选文献最佳实践）：
    第一层：安全性一票否决（硬筛选）
    第二层：六维度加权评分
    1. genome_quality (0.10) — 基因组质量（ANI、大小、GC）
    2. gi_survival (0.25) — 胃肠存活潜力（表型 + 基因组）
    3. adhesion (0.20) — 黏附定植潜力（表型 + 基因组）
    4. antagonism (0.20) — 拮抗活性（表型 + 基因组）
    5. functional (0.15) — 功能代谢潜力（BSH 活性 + EPS 产量）
    6. industrial (0.10) — 工艺适应性（冻干存活率）
"""
from __future__ import annotations
import logging
from typing import Dict

import pandas as pd

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# 工具函数
# ---------------------------------------------------------------------------

def min_max_scale(value: float, min_value: float, max_value: float) -> float:
    """将单个数值线性归一化到 [0, 100]。"""
    if pd.isna(value):
        return 0.0
    if max_value == min_value:
        return 0.0
    value = max(min_value, min(float(value), max_value))
    return 100.0 * (value - min_value) / (max_value - min_value)


def min_max_series(series: pd.Series, rule: Dict[str, float]) -> pd.Series:
    """对 Series 逐元素做 min-max 归一化，返回 [0, 100] 的 Series。"""
    return series.apply(lambda x: min_max_scale(x, rule["min"], rule["max"]))


# ---------------------------------------------------------------------------
# 主评分类
# ---------------------------------------------------------------------------

class StrainScorer:
    def __init__(self, config: dict):
        self.config = config

    # ------------------------------------------------------------------
    # 第一层：安全性一票否决
    # ------------------------------------------------------------------
    def apply_hard_filters(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        对每株菌执行安全性硬筛选，记录淘汰原因。
        任一条件触发即标记 passed_hard_filter = False。
        """
        filters = self.config["hard_filters"]
        allowed_hemolysis = {v.lower() for v in filters["hemolysis_allowed"]}
        allowed_ba = {v.lower() for v in filters["biogenic_amine_risk_allowed"]}

        df = df.copy()
        reasons_list = []

        for _, row in df.iterrows():
            row_reasons = []

            if float(row.get("mobile_amr_gene_count", 0) or 0) > filters["mobile_amr_gene_count_max"]:
                row_reasons.append("mobile_amr_gene_count超标")

            if float(row.get("virulence_gene_count", 0) or 0) > filters["virulence_gene_count_max"]:
                row_reasons.append("virulence_gene_count超标")

            hemolysis = str(row.get("hemolysis_result", "")).strip().lower()
            if hemolysis not in allowed_hemolysis:
                row_reasons.append(f"hemolysis_result={hemolysis}")

            ba_risk = str(row.get("biogenic_amine_risk", "")).strip().lower()
            if ba_risk not in allowed_ba:
                row_reasons.append(f"biogenic_amine_risk={ba_risk}")

            reasons_list.append("; ".join(row_reasons))

        df["hard_filter_fail_reason"] = reasons_list
        df["passed_hard_filter"] = df["hard_filter_fail_reason"].eq("")

        n_pass = df["passed_hard_filter"].sum()
        n_fail = len(df) - n_pass
        logger.info("硬筛选完成：通过 %d 株，淘汰 %d 株", n_pass, n_fail)
        return df

    # ------------------------------------------------------------------
    # 第二层：六维度综合评分
    # ------------------------------------------------------------------
    def compute_dimension_scores(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        计算六个维度得分及加权总分。
        被硬筛选淘汰的菌株总分强制置 0，但各维度分仍保留（便于分析淘汰原因）。
        """
        df = df.copy()
        norm = self.config["normalization"]
        rules = self.config["scoring_rules"]
        weights = self.config["weights"]
        gq_cfg = self.config.get("genome_quality", {})

        # ── 1. 基因组质量分 ──────────────────────────────────────────────
        ani_min = gq_cfg.get("ani_min_threshold", 95.0)
        ani_max = gq_cfg.get("ani_max_threshold", 100.0)
        ani_score = min_max_series(df["ani_identity"].fillna(0), {"min": ani_min, "max": ani_max})

        gs_min = gq_cfg.get("genome_size_min", 1_500_000)
        gs_max = gq_cfg.get("genome_size_max", 4_500_000)
        gs_score = df["genome_size_bp"].fillna(0).apply(
            lambda x: 100.0 if gs_min <= x <= gs_max else max(
                0.0, 100.0 - abs(x - (gs_min + gs_max) / 2) / ((gs_max - gs_min) / 2) * 100
            )
        )

        gc_min = gq_cfg.get("gc_min", 34.0)
        gc_max = gq_cfg.get("gc_max", 52.0)
        gc_score = df["gc_content"].fillna(0).apply(
            lambda x: 100.0 if gc_min <= x <= gc_max else max(
                0.0, 100.0 - abs(x - (gc_min + gc_max) / 2) / ((gc_max - gc_min) / 2) * 100
            )
        )

        df["genome_quality_score"] = (
            ani_score * 0.6 + gs_score * 0.2 + gc_score * 0.2
        ).clip(0, 100).round(2)

        # ── 2. 胃肠存活潜力分 ────────────────────────────────────────────
        phenotype_survival = (
            min_max_series(df["acid_survival_rate"].fillna(0), norm["acid_survival_rate"]) * 0.5
            + min_max_series(df["bile_survival_rate"].fillna(0), norm["bile_survival_rate"]) * 0.5
        )
        genomic_survival = (
            df["stress_response_gene_count"].fillna(0) * rules["stress_gene_bonus_per_gene"]
            + df["bsh_gene_count"].fillna(0) * rules["bsh_gene_bonus_per_gene"]
        ).clip(0, 100)

        df["gi_survival_score"] = (
            phenotype_survival * 0.6 + genomic_survival * 0.4
        ).clip(0, 100).round(2)

        # ── 3. 黏附定植潜力分 ────────────────────────────────────────────
        phenotype_adhesion = min_max_series(df["adhesion_rate"].fillna(0), norm["adhesion_rate"])
        genomic_adhesion = (
            df["adhesion_gene_count"].fillna(0) * rules["adhesion_gene_bonus_per_gene"]
            + df["eps_cluster_present"].fillna(0) * rules["eps_cluster_bonus"]
        ).clip(0, 100)

        df["adhesion_score"] = (
            phenotype_adhesion * 0.6 + genomic_adhesion * 0.4
        ).clip(0, 100).round(2)

        # ── 4. 拮抗活性分 ────────────────────────────────────────────────
        phenotype_antag = min_max_series(df["antagonism_score"].fillna(0), norm["antagonism_score"])
        genomic_antag = (
            df["bacteriocin_cluster_count"].fillna(0) * rules["bacteriocin_bonus_per_cluster"]
        ).clip(0, 100)

        df["antagonism_score_dim"] = (
            phenotype_antag * 0.7 + genomic_antag * 0.3
        ).clip(0, 100).round(2)

        # ── 5. 功能代谢潜力分 ────────────────────────────────────────────
        df["functional_score"] = (
            min_max_series(df["bsh_activity"].fillna(0), norm["bsh_activity"]) * 0.5
            + min_max_series(df["eps_yield"].fillna(0), norm["eps_yield"]) * 0.5
        ).clip(0, 100).round(2)

        # ── 6. 工艺适应性分 ──────────────────────────────────────────────
        df["industrial_score"] = (
            min_max_series(df["freeze_dry_survival_rate"].fillna(0), norm["freeze_dry_survival_rate"])
        ).clip(0, 100).round(2)

        # ── 加权总分 ─────────────────────────────────────────────────────
        df["total_score"] = (
            df["genome_quality_score"] * weights["genome_quality_score"]
            + df["gi_survival_score"] * weights["gi_survival_score"]
            + df["adhesion_score"] * weights["adhesion_score"]
            + df["antagonism_score_dim"] * weights["antagonism_score"]
            + df["functional_score"] * weights["functional_score"]
            + df["industrial_score"] * weights["industrial_score"]
        ).round(2)

        df.loc[~df["passed_hard_filter"], "total_score"] = 0.0

        logger.info(
            "评分完成：最高分 %.2f，最低分（通过筛选）%.2f",
            df["total_score"].max(),
            df.loc[df["passed_hard_filter"], "total_score"].min() if df["passed_hard_filter"].any() else 0.0,
        )
        return df

    # ------------------------------------------------------------------
    # 维度列名（供外部模块引用）
    # ------------------------------------------------------------------
    DIMENSION_COLS = [
        "genome_quality_score",
        "gi_survival_score",
        "adhesion_score",
        "antagonism_score_dim",
        "functional_score",
        "industrial_score",
    ]

    DIMENSION_LABELS = {
        "genome_quality_score": "基因组质量",
        "gi_survival_score": "胃肠存活",
        "adhesion_score": "黏附定植",
        "antagonism_score_dim": "拮抗活性",
        "functional_score": "功能代谢",
        "industrial_score": "工艺适应",
    }
