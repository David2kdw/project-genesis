"""Chapter 30, retain either all questions or only batches of returned letters."""
import argparse
from pathlib import Path

from ..models.returned import designs
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "returned"


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for length, design, passed, miss in designs(511, 40):
        if not 0 <= miss <= passed <= 1 or not passed:
            raise ValueError("selection or nesting failed")
        rows.append(dict(names=length, letters=length-1, design=design, all=float(1-miss),
                         selected=float(passed), selected_solved=float(passed-miss),
                         given_selected=float(1-miss/passed)))
    dump(out, "segments", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    run(parser.parse_args().out)
