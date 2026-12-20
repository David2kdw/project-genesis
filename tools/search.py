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
FIELDS = "id,doi,display_name,publication_year,authorships,abstract_inverted_index,open_access,locations,primary_location,type"


def fetch(query: str) -> dict:
    url = "https://api.openalex.org/works?" + urlencode(
        dict(search=query, filter="to_publication_date:2026-12-19", per_page=12,
             page=1, select=FIELDS)
    )
    req = Request(url, headers={"User-Agent": "ProjectGenesis-EvidenceMap/1.0 (academic research)"})
    try:
        response = urlopen(req, timeout=40)
    except HTTPError as e:
        print(e, {k: v for k, v in e.headers.items()
                  if k.lower().startswith(("retry", "x-ratelimit"))}, e.read(400))
        raise
    with response as r:
        record = json.load(r)
        left = r.headers.get("x-ratelimit-remaining-usd")
    return {"url": url, "time": datetime.now(timezone.utc).isoformat(),
            "remaining": left, "meta": record["meta"], "results": record["results"]}


def search(out: Path) -> None:
    out.mkdir(exist_ok=True, parents=True)
    rows, retrievals, seen = [], [], {}
    for code, query in json.loads(QUESTIONS.read_text(encoding="utf8")):
        path = out / f"{code}.json"
        if not path.exists():
            data = fetch(query)
            path.write_text(json.dumps(data, ensure_ascii=False), encoding="utf8")
            time.sleep(1.3)
        data = json.loads(path.read_text(encoding="utf8"))
        print(code, len(data["results"]), data["time"], flush=True)
        retrievals.append((code, data["time"], data["url"], data["meta"]["count"], len(data["results"])))
        for rank, item in enumerate(data["results"], 1):
            label = f"{code}.{rank:02d}"
            key = (item.get("doi") or item["id"]).lower().strip()
            main = seen.setdefault(key, label)
            rows.append((label, main, item["id"].split("/")[-1],
                         (item["doi"] or "").removeprefix("https://doi.org/"),
                         item["publication_year"], item["type"],
                         " ".join((item["display_name"] or "").split())))
        if data.get("remaining") and float(data["remaining"]) < .002:
            print("Stopped before reaching shared free quota")
            break
    for fname, hdr, records in [
        ("hits", "rank primary openalex doi year type title", rows),
        ("retrievals", "query utc url total returned", retrievals),
    ]:
        with (out / f"{fname}.tsv").open("w", encoding="utf8", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(hdr.split())
            w.writerows(records)
    print(f"{len(seen)} distinct of {len(rows)} hits")


if __name__ == "__main__":
    search(Path(sys.argv[1]))
