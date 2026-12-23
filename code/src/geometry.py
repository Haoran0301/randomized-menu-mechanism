"""Physical triangle geometry, affine coordinate pullback, and base parameter loaders."""
from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
import json
import os
from pathlib import Path

from . import base_partition as bp

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "data"

MARGIN_H = F(1, 400)
MARGIN_K = 1 - MARGIN_H


def tariffs_path() -> Path:
    """Locate the upper-edge tariff table (data/upper_tariffs.txt or MECHANISM_TARIFFS_PATH)."""
    if "MECHANISM_TARIFFS_PATH" in os.environ:
        p = Path(os.environ["MECHANISM_TARIFFS_PATH"])
        if p.is_file():
            return p
    p = DATA_DIR / "upper_tariffs.txt"
    if p.is_file():
        return p
    raise FileNotFoundError(
        f"Missing {p}. Unpack upper_tariffs.txt into data/ (or set MECHANISM_TARIFFS_PATH)."
    )


@lru_cache(None)
def input_faces():
    doc = json.loads((DATA_DIR / "surface.json").read_bytes())
    return bp.partition(doc["base"])


@lru_cache(None)
def roots():
    entries = input_faces()
    marked = {r[0] for r in json.loads((DATA_DIR / "affine_tariffs.json").read_bytes())["cells"]}
    caps = [list(map(int, row.split())) for row in (DATA_DIR / "allocation_caps.tsv").read_text().splitlines()]
    result = []
    for i, ((t, planes), row) in enumerate(zip(entries, caps, strict=True)):
        tri = [tuple((v - MARGIN_H) / MARGIN_K for v in u) for u in t]
        fs = [((m + MARGIN_H * (x + y - 1 - int(j == 2))) / MARGIN_K, x, y) for j, (m, x, y) in enumerate(planes)]
        c = tuple(F(row[j], 10**12) / MARGIN_K for j in (0, 1, 3, 4))
        result.append((tri, fs, (int(i in marked),), c, False))
    return result
