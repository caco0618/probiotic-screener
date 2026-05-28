"""
report.py — Markdown 报告生成模块
修复：列名与 scoring.py 保持一致（antagonism_score_dim）
新增：统计摘要、各维度均值、淘汰原因汇总
"""
from __future__ import annotations

import pandas as pd

from src.scoring import StrainScorer


def build_markdown_summary(df: pd.DataFrame, top_n: int = 10) -> str:
    total = len(df)
    passed = int(df["passed_hard_filter"].sum())
    failed = total - passed

    top_df = (
        df[df["passed_hard_filter"]]
        .sort_values("total_score", ascending=False)
        .head(top_n)
    )

    dim_cols = StrainScorer.DIMENSION_COLS
    dim_labels = StrainScorer.DIMENSION_LABELS

    lines = []
    lines.append("# 乳酸菌筛选结果摘要")
    lines.append("")

    lines.append(f"- **总菌株数**：{total}")
    lines.append(f"- **通过硬筛选**：{passed}")
    lines.append(f"- **被淘汰**：{failed}")
    lines.append("")

    # 各维度均值统计
    if passed > 0:
        lines.append("## 通过菌株各维度均值")
        lines.append("")
        passed_df = df[df["passed_hard_filter"]]
        lines.append("| 维度 | 均值 | 最高 | 最低 |")
        lines.append("|------|-----:|-----:|-----:|")
        for col in dim_cols:
            if col in passed_df.columns:
                label = dim_labels.get(col, col)
                lines.append(
                    f"| {label} | {passed_df[col].mean():.1f} | "
                    f"{passed_df[col].max():.1f} | {passed_df[col].min():.1f} |"
                )
        lines.append("")

    # Top 候选菌株表
    lines.append(f"## Top {min(top_n, len(top_df))} 候选菌株")
    lines.append("")
    header_cols = ["strain_id", "species", "total_score"] + dim_cols
    header_labels = ["菌株ID", "物种", "总分"] + [dim_labels.get(c, c) for c in dim_cols]
    lines.append("| " + " | ".join(header_labels) + " |")
    lines.append("|" + "|".join(["---" if i < 2 else "---:" for i in range(len(header_labels))]) + "|")

    for _, row in top_df.iterrows():
        vals = []
        for col in header_cols:
            v = row.get(col, "")
            if isinstance(v, float):
                vals.append(f"{v:.2f}")
            else:
                vals.append(str(v))
        lines.append("| " + " | ".join(vals) + " |")

    lines.append("")

    # 淘汰菌株原因汇总
    if failed > 0:
        lines.append("## 淘汰菌株原因")
        lines.append("")
        failed_df = df[~df["passed_hard_filter"]][["strain_id", "species", "hard_filter_fail_reason"]]
        lines.append("| 菌株ID | 物种 | 淘汰原因 |")
        lines.append("|--------|------|---------|")
        for _, row in failed_df.iterrows():
            lines.append(f"| {row['strain_id']} | {row['species']} | {row['hard_filter_fail_reason']} |")
        lines.append("")

    # 建议
    lines.append("## 后续建议")
    lines.append("")
    lines.append("1. 优先对 Top 候选株开展黏附（Caco-2/HT-29 细胞）、拮抗（抑菌圈）和动物模型验证。")
    lines.append("2. 对未通过硬筛选的菌株，优先复核耐药/溶血/毒力相关原始证据。")
    lines.append("3. 可引入转录组、代谢组（SCFA、GABA、抗氧化活性）数据扩展功能代谢维度。")
    lines.append("4. 建议对 Top 5 菌株进行比较基因组分析（pangenome），识别特异性功能基因簇。")
    lines.append("")

    return "\n".join(lines)
