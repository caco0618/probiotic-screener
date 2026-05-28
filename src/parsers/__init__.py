# parsers package — 真实数据流接入模块
from .prokka_parser import parse_prokka_dir
from .amr_parser import parse_card_dir, parse_resfinder_dir
from .vfdb_parser import parse_vfdb_dir

__all__ = [
    "parse_prokka_dir",
    "parse_card_dir",
    "parse_resfinder_dir",
    "parse_vfdb_dir",
]
