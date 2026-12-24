"""Small deterministic tabular outputs shared by Phase II experiments."""
import csv
from pathlib import Path

import numpy as np


def dump(root: Path, name: str, rows: list[dict]):
    def pretty(v):
        if isinstance(v, (float, np.floating)):
            return format(v, ".12g")
        return v

    with (root / f"{name}.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: pretty(v) for k, v in row.items()})
