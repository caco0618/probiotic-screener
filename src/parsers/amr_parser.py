"""
amr_parser.py — 耐药基因解析器

支持格式：
  - CARD RGI JSON
  - ResFinder TSV
"""
from __future__ import annotations
import json
import logging
from pathlib import Path
from typing import Optional

import pandas as pd

logger = logging.getLogger(__name__)

MOBILE_KEYWORDS = [
    "mobile element", "plasmid", "transposon", "integron",
    "insertion sequence", "conjugative", "tn", "is element",
]


def _is_mobile(text: str) -> bool:
    text_lower = text.lower()
    return any(kw in text_lower for kw in MOBILE_KEYWORDS)


def _parse_card_json(path: Path) -> dict:
    """解析 CARD RGI JSON 输出。"""
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)

    amr_count = 0
    mobile_count = 0

    for key, hit in data.items():
        if key in ("_metadata", "data_type"):
            continue
        if not isinstance(hit, dict):
            continue

        for hsp_key, hsp in hit.items():
            if not isinstance(hsp, dict):
                continue
            if hsp.get("type_match") in ("Strict", "Perfect"):
                amr_count += 1
                aro_categories = hsp.get("ARO_category", {})
                category_text = " ".join(
                    str(v.get("category_aro_name", ""))
                    for v in aro_categories.values()
                    if isinstance(v, dict)
                )
                if _is_mobile(category_text):
                    mobile_count += 1
                break

    return {"amr_gene_count": amr_count, "mobile_amr_gene_count": mobile_count}


def _parse_resfinder_tsv(path: Path) -> dict:
    """解析 ResFinder 输出。"""
    amr_count = 0
    mobile_count = 0

    try:
        df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    except Exception as exc:
        logger.error("解析 ResFinder TSV 失败：%s — %s", path, exc)
        return {"amr_gene_count": 0, "mobile_amr_gene_count": 0}

    contig_col = next((c for c in df.columns if "contig" in c.lower()), None)
    gene_col = next((c for c in df.columns if "resistance gene" in c.lower() or c.lower() == "gene"), None)

    for _, row in df.iterrows():
        if gene_col and str(row.get(gene_col, "")).strip() in ("", "Resistance gene"):
            continue
        amr_count += 1
        contig_text = str(row.get(contig_col, "")) if contig_col else ""
        if _is_mobile(contig_text):
            mobile_count += 1

    return {"amr_gene_count": amr_count, "mobile_amr_gene_count": mobile_count}


def parse_card_dir(
    card_dir: str,
    strain_id_from_filename: bool = True,
) -> pd.DataFrame:
    """批量解析 CARD RGI JSON 目录。"""
    card_dir = Path(card_dir)
    if not card_dir.exists():
        raise FileNotFoundError(f"CARD 目录不存在：{card_dir}")

    records = []
    for fpath in sorted(card_dir.glob("*.json")):
        strain_id = fpath.stem if strain_id_from_filename else fpath.name
        try:
            counts = _parse_card_json(fpath)
        except Exception as exc:
            logger.error("解析 CARD JSON 失败：%s — %s", fpath, exc)
            counts = {"amr_gene_count": 0, "mobile_amr_gene_count": 0}
        counts["strain_id"] = strain_id
        records.append(counts)
        logger.info("CARD 解析：%s → AMR=%d, 移动性=%d",
                    strain_id, counts["amr_gene_count"], counts["mobile_amr_gene_count"])

    df = pd.DataFrame(records)
    logger.info("CARD 解析完成：共 %d 株", len(df))
    return df


def parse_resfinder_dir(
    resfinder_dir: str,
    strain_id_from_dirname: bool = True,
) -> pd.DataFrame:
    """批量解析 ResFinder 输出目录。"""
    resfinder_dir = Path(resfinder_dir)
    if not resfinder_dir.exists():
        raise FileNotFoundError(f"ResFinder 目录不存在：{resfinder_dir}")

    records = []
    tsv_files = list(resfinder_dir.rglob("ResFinder_results_tab.txt"))
    if not tsv_files:
        tsv_files = list(resfinder_dir.glob("*_ResFinder_results_tab.txt"))

    for fpath in sorted(tsv_files):
        if strain_id_from_dirname:
            strain_id = (fpath.parent.name if fpath.parent != resfinder_dir
                         else fpath.stem.replace("_ResFinder_results_tab", ""))
        else:
            strain_id = fpath.stem

        counts = _parse_resfinder_tsv(fpath)
        counts["strain_id"] = strain_id
        records.append(counts)
        logger.info("ResFinder 解析：%s → AMR=%d, 移动性=%d",
                    strain_id, counts["amr_gene_count"], counts["mobile_amr_gene_count"])

    df = pd.DataFrame(records)
    logger.info("ResFinder 解析完成：共 %d 株", len(df))
    return df
