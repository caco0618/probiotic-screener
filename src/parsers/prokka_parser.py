"""
prokka_parser.py — Prokka / Bakta 注释结果解析器
"""
from __future__ import annotations
import logging
import re
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

logger = logging.getLogger(__name__)

DEFAULT_KEYWORDS: Dict[str, List[str]] = {
    "bsh_gene": [
        "bile salt hydrolase", "choloylglycine hydrolase", "bsh",
        "conjugated bile acid hydrolase",
    ],
    "adhesion_gene": [
        "mucus-binding", "fibronectin", "sortase", "mub", "adhesin",
        "surface layer", "s-layer", "mucin", "collagen-binding",
        "fibronectin-binding", "laminin-binding",
    ],
    "stress_response_gene": [
        "heat shock", "cold shock", "dnak", "groel", "clpb", "clpp",
        "osmotic stress", "oxidative stress", "universal stress",
        "small heat shock", "hsp", "chaperone",
    ],
    "bacteriocin_cluster": [
        "bacteriocin", "plantaricin", "nisin", "pediocin", "lacticin",
        "gassericin", "acidocin", "helveticin", "sakacin",
        "antimicrobial peptide",
    ],
    "eps_cluster": [
        "exopolysaccharide", "eps biosynthesis", "glycosyltransferase",
        "capsular polysaccharide", "wzx", "wzy", "wze",
    ],
}


def _match_keywords(text: str, keywords: List[str]) -> bool:
    """不区分大小写的关键词匹配。"""
    text_lower = text.lower()
    return any(kw in text_lower for kw in keywords)


def _parse_prokka_tsv(path: Path, keywords: Dict[str, List[str]]) -> Dict[str, int]:
    """解析 Prokka TSV 格式。"""
    df = pd.read_csv(path, sep="\t", comment="#", dtype=str).fillna("")
    product_col = next((c for c in df.columns if "product" in c.lower()), None)
    gene_col = next((c for c in df.columns if c.lower() in ("gene", "gene_name")), None)

    counts: Dict[str, int] = {k: 0 for k in keywords}
    for _, row in df.iterrows():
        text = " ".join(filter(None, [
            str(row.get(product_col, "")) if product_col else "",
            str(row.get(gene_col, "")) if gene_col else "",
        ]))
        for feat, kws in keywords.items():
            if _match_keywords(text, kws):
                counts[feat] += 1
    return counts


def _parse_bakta_tsv(path: Path, keywords: Dict[str, List[str]]) -> Dict[str, int]:
    """解析 Bakta TSV 格式。"""
    df = pd.read_csv(path, sep="\t", comment="#", dtype=str).fillna("")
    product_col = next((c for c in df.columns if "product" in c.lower()), None)
    gene_col = next((c for c in df.columns if c.lower() == "gene"), None)

    counts: Dict[str, int] = {k: 0 for k in keywords}
    for _, row in df.iterrows():
        text = " ".join(filter(None, [
            str(row.get(product_col, "")) if product_col else "",
            str(row.get(gene_col, "")) if gene_col else "",
        ]))
        for feat, kws in keywords.items():
            if _match_keywords(text, kws):
                counts[feat] += 1
    return counts


def _parse_gff3(path: Path, keywords: Dict[str, List[str]]) -> Dict[str, int]:
    """解析标准 GFF3 格式。"""
    counts: Dict[str, int] = {k: 0 for k in keywords}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            attrs = parts[8]
            product = re.search(r"product=([^;]+)", attrs)
            name = re.search(r"Name=([^;]+)", attrs)
            text = " ".join(filter(None, [
                product.group(1) if product else "",
                name.group(1) if name else "",
            ]))
            for feat, kws in keywords.items():
                if _match_keywords(text, kws):
                    counts[feat] += 1
    return counts


def _parse_single_file(
    path: Path,
    keywords: Dict[str, List[str]],
) -> Optional[Dict[str, int]]:
    """根据文件扩展名选择解析器。"""
    suffix = path.suffix.lower()
    try:
        if suffix in (".gff", ".gff3"):
            return _parse_gff3(path, keywords)
        elif suffix == ".tsv":
            with open(path, encoding="utf-8", errors="replace") as fh:
                header = fh.readline().lower()
            if "locus_tag" in header or "ec_number" in header:
                return _parse_prokka_tsv(path, keywords)
            else:
                return _parse_bakta_tsv(path, keywords)
        else:
            logger.warning("不支持的文件格式，跳过：%s", path)
            return None
    except Exception as exc:
        logger.error("解析文件 %s 失败：%s", path, exc)
        return None


def parse_prokka_dir(
    annotation_dir: str,
    keywords: Optional[Dict[str, List[str]]] = None,
    strain_id_from_filename: bool = True,
) -> pd.DataFrame:
    """批量解析注释目录，返回 genome_features DataFrame。"""
    annotation_dir = Path(annotation_dir)
    if not annotation_dir.exists():
        raise FileNotFoundError(f"注释目录不存在：{annotation_dir}")

    kws = keywords or DEFAULT_KEYWORDS
    records = []

    supported_exts = {".tsv", ".gff", ".gff3"}
    files = [f for f in annotation_dir.iterdir() if f.suffix.lower() in supported_exts]

    if not files:
        logger.warning("注释目录中未找到支持的文件：%s", annotation_dir)
        return pd.DataFrame()

    for fpath in sorted(files):
        strain_id = fpath.stem if strain_id_from_filename else fpath.name
        counts = _parse_single_file(fpath, kws)
        if counts is None:
            continue

        records.append({
            "strain_id": strain_id,
            "bsh_gene_count": counts.get("bsh_gene", 0),
            "adhesion_gene_count": counts.get("adhesion_gene", 0),
            "stress_response_gene_count": counts.get("stress_response_gene", 0),
            "bacteriocin_cluster_count": min(counts.get("bacteriocin_cluster", 0), 10),
            "eps_cluster_present": int(counts.get("eps_cluster", 0) > 0),
        })
        logger.info("解析完成：%s → BSH=%d, 黏附=%d, 应激=%d, 细菌素=%d, EPS=%d",
                    strain_id,
                    records[-1]["bsh_gene_count"],
                    records[-1]["adhesion_gene_count"],
                    records[-1]["stress_response_gene_count"],
                    records[-1]["bacteriocin_cluster_count"],
                    records[-1]["eps_cluster_present"])

    df = pd.DataFrame(records)
    logger.info("Prokka/Bakta 解析完成：共 %d 株", len(df))
    return df
