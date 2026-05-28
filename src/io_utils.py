"""
io_utils.py — 文件读写工具
修复：read_csv 加 encoding 参数，save_csv/save_text 统一编码
"""
from pathlib import Path
import logging

import pandas as pd

logger = logging.getLogger(__name__)


def read_csv(path: str | Path, encoding: str = "utf-8") -> pd.DataFrame:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"File not found: {path}")
    df = pd.read_csv(path, encoding=encoding)
    logger.debug("Loaded %s: %d rows × %d cols", path.name, len(df), len(df.columns))
    return df


def save_csv(df: pd.DataFrame, path: str | Path, encoding: str = "utf-8") -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, encoding=encoding)
    logger.info("Saved CSV → %s (%d rows)", path.name, len(df))


def save_text(text: str, path: str | Path, encoding: str = "utf-8") -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding=encoding)
    logger.info("Saved text → %s", path.name)
