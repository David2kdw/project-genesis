"""Extract published visit histograms from two checksummed local text files.

This optional audit never downloads, sources, evaluates or imports R programs.
Source and attribution: data/visits/README.md.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re

ARCHIVE = Path(__file__).resolve().parents[1]/"data"/"visits"/"histograms.json"
INPUTS = (
    ("Example1_fisher_data.r", "d513ef820b79fce9bb4452f7737a067b90cc0cd3ebb95bc61242bb7297e3897d",
     8, 464, {"fisher_data":400}),
    ("Example2_BBS_data.r", "a41030babaa7bbd50fc7d494df9023dc6c112e4165602dbb7bbed6b6ecf861cb",
     11, 50, {"bluejay":17, "catbird":31, "yellowthroat":14, "treeswallow":21, "songsparrow":24}),
)


def parse_literal(line, m):
    if not re.fullmatch(r"rep\(\d+,\d+\)(,rep\(\d+,\d+\))*", line, re.ASCII):
        raise ValueError("unrecognized histogram")
    frequencies = [0]*(m+1)
    for k, n in re.findall(r"rep\((\d+),(\d+)\)", line):
        k, n = int(k), int(n)
        if not 0 <= k <= m or frequencies[k] or n < 1:
            raise ValueError("invalid histogram entry")
        frequencies[k] = n
    return frequencies


def extract(directory, prefix=""):
    tables = {}
    for name, digest, m, sites, keys in INPUTS:
        raw = (directory/(prefix+name)).read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f"{name}: wrong version")
        text = raw.decode("utf-8").replace("\r\n","\n")
        if not re.search(fr"\btau\s*=\s*{m}\b", text):
            raise ValueError("number of visits")
        for key, zeros in keys.items():
            s, = re.findall(rf"^{key}\s*=\s*c\((.*)\)\s*$", text, re.M)
            values = parse_literal(s.replace(" ",""), m)
            # Released song sparrow vector has 48 sites, despite 50 in HH23 §5.2.
            expected = 48 if key == "songsparrow" else sites
            if sum(values) != expected or values[0] != zeros:
                raise ValueError(f"{key}: inconsistent site count")
            tables[key.removesuffix("_data")] = values
    return tables


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--prefix", default="")
    p.add_argument("--write", action="store_true", help="write the input JSON rather than compare")
    args = p.parse_args()
    data = extract(args.directory, args.prefix)
    if args.write:
        ARCHIVE.parent.mkdir(parents=True, exist_ok=True)
        ARCHIVE.write_text("{\n"+",\n".join(f'  "{k}": {v}' for k,v in data.items())+"\n}\n",
                           encoding="utf8")
    if data != json.loads(ARCHIVE.read_text(encoding="utf8")):
        raise ValueError("archived counts differ")
    print(f"Verified all {len(data)} histograms")


if __name__ == "__main__":
    main()
