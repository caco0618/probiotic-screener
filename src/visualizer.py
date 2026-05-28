"""
visualizer.py — 可视化模块

每次运行自动生成四张图表，保存至 output/figures/：
  1. radar_top10.png — Top N 菌株六维度雷达图
  2. heatmap_scores.png — 所有菌株 × 六维度得分热图（行聚类）
  3. barplot_total.png — 所有菌株总分排名柱状图（通过/淘汰分色）
  4. scatter_gi_adhesion.png — 胃肠存活 vs 黏附得分散点图（气泡大小=总分）
"""
from __future__ import annotations
import logging
import math
from pathlib import Path
from typing import List, Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import seaborn as sns

from src.scoring import StrainScorer

logger = logging.getLogger(__name__)

COLOR_PASS = "#75A025"
COLOR_FAIL = "#E05C5C"
COLOR_ACCENT = "#0279EE"
PALETTE_RADAR = [
    "#0279EE", "#75A025", "#FF9400", "#E9ED4C",
    "#FD9BED", "#000000", "#8B4513", "#20B2AA",
    "#9370DB", "#FF6347",
]

DIM_COLS = StrainScorer.DIMENSION_COLS
USE_CHINESE_LABELS = False
_LABELS_ZH = [StrainScorer.DIMENSION_LABELS[c] for c in DIM_COLS]
_LABELS_EN = ["Genome Quality", "GI Survival", "Adhesion", "Antagonism", "Functional", "Industrial"]
DIM_LABELS = _LABELS_ZH if USE_CHINESE_LABELS else _LABELS_EN


def _setup_style() -> None:
    plt.rcParams.update({
        "font.family": ["DejaVu Sans", "Liberation Sans", "Ubuntu", "sans-serif"],
        "axes.unicode_minus": False,
        "figure.dpi": 150,
        "savefig.dpi": 150,
        "savefig.bbox": "tight",
    })
    sns.set_theme(style="whitegrid", palette="muted")


def plot_radar(
    df: pd.DataFrame,
    output_path: Path,
    top_n: int = 10,
) -> None:
    """绘制 Top N 菌株六维度雷达图。"""
    _setup_style()

    top_df = (
        df[df["passed_hard_filter"]]
        .sort_values("total_score", ascending=False)
        .head(top_n)
    )
    if top_df.empty:
        logger.warning("无通过筛选的菌株，跳过雷达图")
        return

    n_dims = len(DIM_COLS)
    angles = np.linspace(0, 2 * np.pi, n_dims, endpoint=False).tolist()
    angles += angles[:1]

    fig, ax = plt.subplots(figsize=(8, 8), subplot_kw={"polar": True})

    for i, (_, row) in enumerate(top_df.iterrows()):
        values = [float(row.get(c, 0)) for c in DIM_COLS]
        values += values[:1]
        color = PALETTE_RADAR[i % len(PALETTE_RADAR)]
        ax.plot(angles, values, "o-", linewidth=1.8, color=color, alpha=0.85)
        ax.fill(angles, values, alpha=0.08, color=color)

    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(DIM_LABELS, fontsize=11)
    ax.set_ylim(0, 100)
    ax.set_yticks([20, 40, 60, 80, 100])
    ax.set_yticklabels(["20", "40", "60", "80", "100"], fontsize=8, color="gray")
    ax.grid(color="gray", linestyle="--", linewidth=0.5, alpha=0.5)

    legend_handles = [
        mpatches.Patch(
            color=PALETTE_RADAR[i % len(PALETTE_RADAR)],
            label=f"{row['strain_id']} ({row['total_score']:.1f})"
        )
        for i, (_, row) in enumerate(top_df.iterrows())
    ]
    ax.legend(
        handles=legend_handles,
        loc="upper right",
        bbox_to_anchor=(1.35, 1.15),
        fontsize=9,
        framealpha=0.8,
    )
    ax.set_title(f"Top {len(top_df)} Candidate Strains - 6-Dimension Radar", fontsize=13, pad=20)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path)
    plt.close(fig)
    logger.info("雷达图已保存：%s", output_path)


def plot_heatmap(
    df: pd.DataFrame,
    output_path: Path,
    max_strains: int = 50,
) -> None:
    """绘制菌株 × 六维度得分热图（行聚类）。"""
    _setup_style()

    plot_df = df.sort_values("total_score", ascending=False).head(max_strains)
    if plot_df.empty:
        logger.warning("无数据，跳过热图")
        return

    score_matrix = plot_df[DIM_COLS].copy()
    score_matrix.index = plot_df["strain_id"].tolist()
    score_matrix.columns = DIM_LABELS

    row_colors = plot_df["passed_hard_filter"].map(
        {True: COLOR_PASS, False: COLOR_FAIL}
    ).tolist()

    n_rows = len(score_matrix)
    fig_height = max(6, n_rows * 0.35 + 2)

    g = sns.clustermap(
        score_matrix,
        cmap="YlOrRd",
        vmin=0, vmax=100,
        row_colors=row_colors,
        row_cluster=True,
        col_cluster=False,
        figsize=(10, fig_height),
        linewidths=0.3,
        linecolor="white",
        annot=n_rows <= 30,
        fmt=".0f",
        annot_kws={"size": 7},
        cbar_kws={"label": "Score (0-100)"},
        dendrogram_ratio=(0.15, 0),
    )
    g.ax_heatmap.set_xlabel("Scoring Dimension", fontsize=11)
    g.ax_heatmap.set_ylabel("Strain", fontsize=11)
    g.ax_heatmap.set_yticklabels(g.ax_heatmap.get_yticklabels(), fontsize=8)
    g.fig.suptitle("Strain Comprehensive Score Heatmap", fontsize=13, y=1.01)

    pass_patch = mpatches.Patch(color=COLOR_PASS, label="Passed Hard Filter")
    fail_patch = mpatches.Patch(color=COLOR_FAIL, label="Eliminated")
    g.ax_heatmap.legend(
        handles=[pass_patch, fail_patch],
        loc="upper right",
        bbox_to_anchor=(1.25, 1.1),
        fontsize=9,
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    g.fig.savefig(output_path)
    plt.close(g.fig)
    logger.info("热图已保存：%s", output_path)


def plot_barplot(
    df: pd.DataFrame,
    output_path: Path,
    top_n: int = 30,
) -> None:
    """绘制总分排名柱状图，通过/淘汰分色。"""
    _setup_style()

    plot_df = df.sort_values("total_score", ascending=False).head(top_n)
    if plot_df.empty:
        logger.warning("无数据，跳过柱状图")
        return

    colors = plot_df["passed_hard_filter"].map(
        {True: COLOR_PASS, False: COLOR_FAIL}
    ).tolist()

    fig_width = max(10, len(plot_df) * 0.45)
    fig, ax = plt.subplots(figsize=(fig_width, 6))

    bars = ax.bar(
        range(len(plot_df)),
        plot_df["total_score"],
        color=colors,
        edgecolor="white",
        linewidth=0.5,
        width=0.7,
    )

    for bar, score in zip(bars, plot_df["total_score"]):
        if score > 0:
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                bar.get_height() + 0.5,
                f"{score:.1f}",
                ha="center", va="bottom", fontsize=7.5, color="#333333",
            )

    ax.set_xticks(range(len(plot_df)))
    ax.set_xticklabels(plot_df["strain_id"].tolist(), rotation=45, ha="right", fontsize=9)
    ax.set_ylabel("Total Score", fontsize=11)
    ax.set_ylim(0, 110)
    ax.set_title("Strain Comprehensive Score Ranking", fontsize=13)

    pass_patch = mpatches.Patch(color=COLOR_PASS, label="Passed Hard Filter")
    fail_patch = mpatches.Patch(color=COLOR_FAIL, label="Eliminated")
    ax.legend(handles=[pass_patch, fail_patch], fontsize=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path)
    plt.close(fig)
    logger.info("柱状图已保存：%s", output_path)


def plot_scatter(
    df: pd.DataFrame,
    output_path: Path,
) -> None:
    """绘制胃肠存活 vs 黏附得分散点图。"""
    _setup_style()

    if "gi_survival_score" not in df.columns or "adhesion_score" not in df.columns:
        logger.warning("缺少 gi_survival_score 或 adhesion_score 列，跳过散点图")
        return

    fig, ax = plt.subplots(figsize=(9, 7))

    for passed, group in df.groupby("passed_hard_filter"):
        color = COLOR_PASS if passed else COLOR_FAIL
        label = "Passed Hard Filter" if passed else "Eliminated"
        sizes = (group["total_score"].clip(lower=1) * 3).tolist()
        ax.scatter(
            group["gi_survival_score"],
            group["adhesion_score"],
            s=sizes,
            c=color,
            alpha=0.75,
            edgecolors="white",
            linewidths=0.5,
            label=label,
        )
        for _, row in group.iterrows():
            ax.annotate(
                row["strain_id"],
                (row["gi_survival_score"], row["adhesion_score"]),
                fontsize=7.5,
                xytext=(4, 4),
                textcoords="offset points",
                color="#333333",
            )

    ax.set_xlabel("GI Survival Score", fontsize=12)
    ax.set_ylabel("Adhesion Score", fontsize=12)
    ax.set_xlim(-5, 105)
    ax.set_ylim(-5, 105)
    ax.set_title("GI Survival vs Adhesion (bubble size = total score)", fontsize=13)
    ax.legend(fontsize=10)
    ax.axhline(50, color="gray", linestyle="--", linewidth=0.8, alpha=0.5)
    ax.axvline(50, color="gray", linestyle="--", linewidth=0.8, alpha=0.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path)
    plt.close(fig)
    logger.info("散点图已保存：%s", output_path)


def generate_all_figures(
    scored_df: pd.DataFrame,
    figures_dir: Path,
    top_n: int = 10,
) -> List[Path]:
    """生成所有可视化图表，返回已生成的图表路径列表。"""
    figures_dir = Path(figures_dir)
    figures_dir.mkdir(parents=True, exist_ok=True)

    generated = []
    paths = {
        "radar": figures_dir / "radar_top10.png",
        "heatmap": figures_dir / "heatmap_scores.png",
        "barplot": figures_dir / "barplot_total.png",
        "scatter": figures_dir / "scatter_gi_adhesion.png",
    }

    try:
        plot_radar(scored_df, paths["radar"], top_n=top_n)
        generated.append(paths["radar"])
    except Exception as exc:
        logger.error("雷达图生成失败：%s", exc)

    try:
        plot_heatmap(scored_df, paths["heatmap"])
        generated.append(paths["heatmap"])
    except Exception as exc:
        logger.error("热图生成失败：%s", exc)

    try:
        plot_barplot(scored_df, paths["barplot"])
        generated.append(paths["barplot"])
    except Exception as exc:
        logger.error("柱状图生成失败：%s", exc)

    try:
        plot_scatter(scored_df, paths["scatter"])
        generated.append(paths["scatter"])
    except Exception as exc:
        logger.error("散点图生成失败：%s", exc)

    logger.info("可视化完成：共生成 %d 张图表", len(generated))
    return generated
