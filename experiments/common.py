"""Small, deterministic output helpers shared by offline experiments."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np


def read(path):
    return json.loads(Path(path).read_text(encoding="utf8"))


def _cell(x):
    if isinstance(x, (float, np.floating)):
        if not math.isfinite(x):
            raise ValueError("use an explicit blank or label for non-finite results")
        if 0 < abs(x) < 1e-8:
            return f"{x:.8g}"
        return f"{x:.11g}"
    return x


def table(path, rows):
    rows = list(rows)
    if not rows:
        raise ValueError(f"refusing to create an empty table: {path}")
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for row in rows:
            if row.keys() != rows[0].keys():
                raise ValueError("inconsistent table columns")
            w.writerow({k: _cell(v) for k, v in row.items()})


def stats(values) -> dict:
    x = np.asarray(values, dtype=float)
    if x.ndim != 1 or len(x) < 2 or not np.isfinite(x).all():
        raise ValueError("expected at least two finite observations")
    lo, med, hi = np.quantile(x, [.025, .5, .975])
    return dict(mean=x.mean(), mcse=x.std(ddof=1)/np.sqrt(len(x)),
                q025=lo, median=med, q975=hi)
