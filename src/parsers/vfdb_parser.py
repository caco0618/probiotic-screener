"""
vfdb_parser.py — VFDB 毒力因子解析器

支持 DIAMOND blastp/blastx 比对 VFDB 的 TSV 输出（--outfmt 6）。
"""
from __future__ import annotations
import logging
from pathlib import Path

import pandas as pd

logger = logging.getLogger(__name__)

BLAST6_COLS = [
    "qseqid", "sseqid", "pident", "length",
    "mismatch", "gapopen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore",
]
BLAST6_EXTENDED_COLS = BLAST6_COLS + ["qlen", "slen"]


def _parse_blast6_tsv(
    path: Path,
    identity_min: float = 80.0,
    coverage_min: float = 80.0,
    evalue_max: float = 1e-5,
) -> int:
    """解析 BLAST/DIAMOND outfmt 6 输出，返回通过阈值的毒力基因命中数。"""
    try:
        df = pd.read_csv(path, sep="\t", header=None, dtype=str)
    except Exception as exc:
        logger.error("读取 VFDB TSV 失败：%s — %s", path, exc)
        return 0

    ncols = len(df.columns)
    if ncols >= 14:
        df.columns = BLAST6_EXTENDED_COLS[:ncols] if ncols <= len(BLAST6_EXTENDED_COLS) else list(range(ncols))
    elif ncols >= 12:
        df.columns = BLAST6_COLS[:ncols]
    else:
        logger.warning("列数不足（%d），跳过：%s", ncols, path)
        return 0

    for col in ["pident", "evalue", "length", "qlen"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    mask = df["pident"] >= identity_min
    mask &= df["evalue"] <= evalue_max

    if "qlen" in df.columns and "length" in df.columns:
        df["qcov"] = df["length"] / df["qlen"] * 100
        mask &= df["qcov"] >= coverage_min

    filtered = df[mask]

    if "qseqid" in filtered.columns:
        unique_hits = filtered.drop_duplicates(subset=["qseqid"])
    else:
        unique_hits = filtered

    return len(unique_hits)


def parse_vfdb_dir(
    vfdb_dir: str,
    identity_min: float = 80.0,
    coverage_min: float = 80.0,
    evalue_max: float = 1e-5,
    strain_id_from_filename: bool = True,
) -> pd.DataFrame:
    """批量解析 VFDB 比对结果目录。"""
    vfdb_dir = Path(vfdb_dir)
    if not vfdb_dir.exists():
        raise FileNotFoundError(f"VFDB 目录不存在：{vfdb_dir}")

    records = []
    tsv_files = list(vfdb_dir.glob("*.tsv")) + list(vfdb_dir.glob("*.txt"))

    if not tsv_files:
        logger.warning("VFDB 目录中未找到 .tsv/.txt 文件：%s", vfdb_dir)
        return pd.DataFrame()

    for fpath in sorted(tsv_files):
        if strain_id_from_filename:
            strain_id = fpath.stem.replace("_vfdb", "").replace("_virulence", "")
        else:
            strain_id = fpath.stem

        count = _parse_blast6_tsv(fpath, identity_min, coverage_min, evalue_max)
        records.append({"strain_id": strain_id, "virulence_gene_count": count})
        logger.info("VFDB 解析：%s → 毒力基因=%d", strain_id, count)

    df = pd.DataFrame(records)
    logger.info("VFDB 解析完成：共 %d 株", len(df))
    return df
