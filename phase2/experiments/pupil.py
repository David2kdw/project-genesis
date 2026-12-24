"""Dissection of one old-world winner, chosen after examining the results.

Reconstruct the polynomial without the codes used in training. Exhaust the
old boards, proving the invariance to the one edit by strict comparisons.
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np

from ..models import seams as m
from ..models.seam_exam import exam, scenes
from .seams import OUT as SOURCE
from .tables import dump

OUT = SOURCE.parent / "pupil"
NAME = "E.early.50.none"
RUN = 118


def coefficient(source=SOURCE):
    with (source / "weights.csv").open() as fh:
        chosen = [r for r in csv.DictReader(fh)
                  if r["case"] == NAME and int(r["run"]) == RUN]
    row, = chosen
    return np.array([int(row[f"w{i}"]) for i in range(33)], dtype=np.int64)


def scores(light, w):
    ports = np.pad(light.astype(np.int64), ((0, 0), (1, 1)))
    windows = np.lib.stride_tricks.sliding_window_view(ports, 4, axis=1)
    x, y, z, t = np.moveaxis(windows, 2, 0)
    phi = np.stack([np.ones_like(x), x, y, z, t, x*x, x*y, x*z, x*t, y*y,
                    y*z, y*t, z*z, z*t, t*t], axis=-1)
    a, b = phi @ w[:15], phi @ w[15:30]
    # No reordering is needed: the decision to test has no ties.
    g = (a == a.max(axis=1, keepdims=True)).sum(axis=1) > 1
    return a, b, b+w[32]*g[:, None]


def exhaust(w):
    masks = np.array(list(product((0, 1), repeat=15)), dtype=np.int8)
    n = len(masks)
    count = Counter()
    if tuple(w[30:]) != (7, 1, 8):
        raise ValueError("the selected policy has changed")
    for true, sign in product(range(16), (-1, 1)):
        ports = np.arange(17)[None, :]
        light = np.where(ports <= true, sign, -sign) * np.pad(
            masks, ((0, 0), (1, 1)), constant_values=1)
        a, _, b = scores(light, w)
        asks = b.max(axis=1) > a.max(axis=1)
        if np.any((b[asks] == b[asks].max(axis=1, keepdims=True)).sum(axis=1) != 1):
            raise ArithmeticError("asked sites must be unique for this policy")
        count["boards", 0] += n
        count["tested", 0] += int(asks.sum())
        lo = np.max(np.where(light == sign, ports, -1), axis=1)
        hi = np.min(np.where(light == -sign, ports, 17), axis=1)
        trial = b.argmax(axis=1)
        if ((trial[asks] < lo[asks]) | (trial[asks] >= hi[asks])).any():
            raise ArithmeticError("test not among candidates")
        for d, amount in zip(*np.unique((hi-lo)[asks], return_counts=True), strict=True):
            count["options", int(d)] += int(amount)
        miss = asks & (trial != true)
        sel = trial[miss]
        margin = (np.where(np.arange(16) == sel[:, None], -9999, a[miss]).max(axis=1)
                  - a[miss, sel])
        if np.any(margin <= 1):
            raise ArithmeticError("a negative result could change this decision")
        for d, amount in zip(*np.unique(margin, return_counts=True), strict=True):
            count["lead_on_miss", int(d)] += int(amount)
    return [dict(quantity=name, size=key, n=value)
            for (name, key), value in sorted(count.items())]


def generate(out, source=SOURCE):
    w = coefficient(source)
    out.mkdir(parents=True, exist_ok=True)
    dump(out, "old", exhaust(w))
    details = []
    for board in scenes(16):
        if board.first == 3 and board.sign == 1:
            a, b0, b = scores(np.array([board.light]), w)
            for i in range(16):
                details.append(dict(question=board.exam, site=i,
                                    candidate=int(i in board.possible), direct=a[0, i],
                                    before=b0[0, i], with_echo=b[0, i]))
    dump(out, "example", details)
    rows = []
    for shift in (1, 0, -1):
        variant = w.copy()
        variant[m.NO] = shift
        rows.append(dict(negative=shift, **exam(variant, 16, True)))
    dump(out, "change", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    generate(args.out, args.source)
