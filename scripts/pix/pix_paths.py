"""Local inputs and outputs for the pixel and TRICERATOPS analyses."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = Path(os.environ.get('TIC_RAW', ROOT / 'local/discovery_2026-12-09/data'))
FIT = Path(os.environ.get('TIC_FIT_OUT', ROOT / 'data/fit'))
FIGURES = Path(os.environ.get('TIC_FIG', ROOT / 'paper/figures'))
# Pixel scripts concatenate filenames to these directory names.
OUT = str(Path(os.environ.get('TIC_PIX_OUT', ROOT / 'local/pix'))) + os.sep
OD = OUT + 'tric' + os.sep
