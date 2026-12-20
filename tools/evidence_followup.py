"""Second pass on the bounded scoping sample. Run only for an online refresh.

Given a private cache directory, save each API response and its local
metadata once. Abstract text never enters the TSV inventory. The optional
'read' subcommand prints descriptions for individual human review offline.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime,timezone
import hashlib
import html
import json
from pathlib import Path
import re
import time
from urllib.parse import urlencode
from urllib.request import Request,urlopen

SOURCES = Path(__file__).resolve().parents[1]/"literature"
API = "https://api.openaire.eu/search/publications?"
DELAY = 11


def load(name):
    with (SOURCES/name).open(encoding="utf8") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def candidates():
    hits = {r["rank"]:r for r in load("hits.tsv")}
    for entry in load("screening.tsv"):
        if entry["decision"]=="open":
            yield hits[entry["rank"]]


def items(x):
    return x if isinstance(x,list) else [x] if x else []


def vals(x):
    return [str(v["$"]) for v in items(x) if isinstance(v,dict) and v.get("$")]


def clean(s):
    return " ".join(html.unescape(re.sub(r"<[^>]*>"," ",s)).split())


def normalize(s):
    return re.sub(r"^(?:doi:|https?://(?:dx\.)?doi\.org/)","",s.strip().lower())


def request_id(doi):
    return API+urlencode(dict(doi=doi,format="json",size=5))


def fetch(cache,row):
    target = cache/(row["rank"]+".json")
    if target.exists():
        return
    url = request_id(row["doi"])
    prior = [p.stat().st_mtime for p in cache.glob("*.json")]
    if prior:
        time.sleep(max(0.,max(prior)+DELAY-time.time()))
    query = Request(url,headers={"User-Agent":"ProjectGenesis-EvidenceMap/1.1 (academic research)"})
    with urlopen(query,timeout=60) as f:
        doc = f.read(4_000_001)
        if len(doc)>4_000_000:
            raise ValueError("large response")
        result = json.loads(doc)
        _ = result["response"]["header"]["total"]["$"]
        envelope = dict(url=url,utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                        sha256=hashlib.sha256(doc).hexdigest(),source=doc.decode("utf8"))
    temp = target.with_suffix(".partial")
    temp.write_text(json.dumps(envelope,ensure_ascii=False),encoding="utf8")
    temp.replace(target)


def entries(cache,row):
    target = cache/(row["rank"]+".json")
    data = json.loads(target.read_text(encoding="utf8"))
    if data["url"]!=request_id(row["doi"]) or hashlib.sha256(
            data["source"].encode("utf8")).hexdigest()!=data["sha256"]:
        raise ValueError("cached response changed")
    root = json.loads(data["source"])["response"]
    head = root["header"]
    query = head.get("query",{}).get("$","")
    if normalize(row["doi"]) not in query.lower():
        raise ValueError("query not confirmed in metadata")
    result = []
    for i,r in enumerate(items((root.get("results") or {}).get("result"))):
        rec = r["metadata"]["oaf:entity"]["oaf:result"]
        pids = vals(rec.get("pid"))
        result.append(dict(index=i,pids=pids,
                           match=normalize(row["doi"]) in map(normalize,pids),
                           titles=vals(rec.get("title")),authors=vals(rec.get("creator")),
                           texts=list(dict.fromkeys(clean(s) for s in vals(rec.get("description"))))))
    manifest = dict(rank=row["rank"],utc=data["utc"],doi=row["doi"],url=data["url"],
                    total=head["total"]["$"],returned=len(result),
                    matches=sum(r["match"] for r in result),
                    descriptions=sum(len(r["texts"]) for r in result if r["match"]),
                    sha256=data["sha256"])
    return manifest,result


def save(path,rows):
    with path.open("w",encoding="utf8",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(args):
    rows = list(candidates())
    if args.ranks:
        if set(args.ranks)-{r["rank"] for r in rows}:
            raise ValueError("not in initial open list")
        rows = [r for r in rows if r["rank"] in args.ranks]
    if args.action=="fetch":
        args.cache.mkdir(parents=True,exist_ok=True)
    records = []
    for row in rows:
        if args.action=="fetch":
            fetch(args.cache,row)
        m,entries_found = entries(args.cache,row)
        records.append(m)
        print(row["rank"],m["total"],m["matches"],m["descriptions"],flush=True)
        if args.action=="read":
            print(row["title"])
            for r in entries_found:
                print("match",r["match"],r["pids"],r["titles"][:3],r["authors"][:8])
                for i,s in enumerate(r["texts"]):
                    print(i,s)
    if args.action=="inventory":
        save(args.cache/"inventory.tsv",records)


if __name__=="__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cache",type=Path)
    ap.add_argument("action",choices=["fetch","inventory","read"])
    ap.add_argument("ranks",nargs="*")
    run(ap.parse_args())
