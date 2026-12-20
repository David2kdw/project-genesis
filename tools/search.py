"""Requery public metadata, without storing copyrighted abstracts in the repo.

Usage: python tools/search.py NEW_DIRECTORY
Do not write over the frozen sample. Dynamic relevance rankings may differ.
"""
from __future__ import annotations

import csv
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

QUESTIONS = Path(__file__).resolve().parents[1] / "literature/queries.json"


def fetch(query: str) -> dict:
    url = "https://api.crossref.org/works?" + urlencode({
        "query.title": query, "filter": "until-pub-date:2026-12-19", "rows": 12
    })
    req = Request(url, headers={"User-Agent": "ProjectGenesis-EvidenceMap/1.0 (academic research)"})
    try:
        response = urlopen(req, timeout=40)
    except HTTPError as e:
        print(e, {k: v for k, v in e.headers.items()
                  if k.lower().startswith(("retry", "x-ratelimit"))}, e.read(400))
        raise
    with response as r:
        record = json.load(r)
    msg = record["message"]
    return {"url": url, "time": datetime.now(timezone.utc).isoformat(),
            "total": msg["total-results"], "results": msg["items"]}


def search(out: Path) -> None:
    out.mkdir(exist_ok=True, parents=True)
    rows, retrievals, seen = [], [], {}
    for code, query in json.loads(QUESTIONS.read_text(encoding="utf8")):
        path = out / f"{code}.json"
        if not path.exists():
            data = fetch(query)
            path.write_text(json.dumps(data, ensure_ascii=False), encoding="utf8")
            time.sleep(22)
        data = json.loads(path.read_text(encoding="utf8"))
        print(code, len(data["results"]), data["time"], flush=True)
        retrievals.append((code, data["time"], data["url"], data["total"], len(data["results"])))
        for rank, item in enumerate(data["results"], 1):
            label = f"{code}.{rank:02d}"
            key = item["DOI"].lower().strip()
            main = seen.setdefault(key, label)
            year = item.get("published", {}).get("date-parts", [[""]])[0][0]
            rows.append((label, main, item["DOI"], year, item["type"],
                         " ".join(" ".join(item.get("title", [])).split())))
    for fname, hdr, records in [
        ("hits", "rank primary doi year type title", rows),
        ("retrievals", "query utc url total returned", retrievals),
    ]:
        with (out / f"{fname}.tsv").open("w", encoding="utf8", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(hdr.split())
            w.writerows(records)
    print(f"{len(seen)} distinct of {len(rows)} hits")


if __name__ == "__main__":
    search(Path(sys.argv[1]))
