"""Paths for the original search and follow-up scripts."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = Path(os.environ.get('TIC_RAW', ROOT / 'local/discovery_2026-12-09/data'))
SEARCH = Path(os.environ.get('TIC_SEARCH_OUT', ROOT / 'local/search'))
FIGURES = Path(os.environ.get('TIC_FIG', ROOT / 'paper/figures'))
