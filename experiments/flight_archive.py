"""D1d. Compare two published data inventories and one published selection mask.

Read only bounded byte ranges of two versioned public archives. The second
comparison reads directory entries and ID tables, not copies of trajectories.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from .common import table
from .flights import OUT,eligible
from .pigeons import BASE,PATH,fetch,filenames,manifest,verify
from .paths import Track,local,norm,separation

SECOND = Path(".local/flightcheck.sparse")
SOURCE2 = "https://ndownloader.figshare.com/files/54281897"
SIZE2 = 1264891399
PARTS2 = (
    (0,2492,"01d3911b8a62de1892935fb6ebeb433b320267e130314fe45e0142f3ae72b78c"),
    (1263946449,SIZE2,"ee7e9ae4e6fd72d8f0ff97a39c1e2d36a00251d0a8b1601239bafcddfd3af298"),
)
BASE2 = "SB_Pigeon_Navigation/original_dataset/"


def inventory(z,base):
    out = {}
    for v in z.infolist():
        fn = v.filename
        if not fn.startswith(base+"raw/") or not fn.lower().endswith(".csv"):
            continue
        key = fn.split("/")[-1].lower()
        if key.startswith("."):
            continue
        if key in out:
            raise ValueError("repeated name")
        out[key] = v.CRC,v.file_size
    return out


def compare(z,z2):
    tags = ("Experimental","FixedPairs","Solo")
    for tag in tags:
        f = "birds"+tag+"Id.txt"
        if z.read(BASE+f).split()!=z2.read(BASE2+f).split():
            raise ValueError("ID mapping differs")
    a,b = inventory(z,BASE),inventory(z2,BASE2)
    common = sum(v==b.get(k) for k,v in a.items())
    extra = {k:v for k,v in b.items() if k not in a}
    repeat = sum(b.get(k.replace("(1).csv",".csv"))==v and k.endswith("(1).csv")
                 for k,v in extra.items())
    return dict(mappings=len(tags),tracks1=len(a),tracks2=len(b),common=common,
                extra=len(extra),copies=repeat)


def flags(z):
    """Read the four known big-endian double arrays, never run R code.

    Only for the verified, specific v1 file. Reject other object layouts.
    """
    data = gzip.decompress(z.read(BASE+"experimentalSelectedReleases.RData"))
    tag = bytes.fromhex("0002000e000001ac")
    indices = [m.end() for m in re.finditer(tag,data)]
    if (not data.startswith(b"RDX3") or len(data)!=13963 or len(indices)!=4 or
            any(x not in data for x in (b"Gen",b"Pair",b"Release",b"Within250"))):
        raise ValueError("unexpected selection mask")
    cols = np.array([np.frombuffer(data,offset=i,dtype=">f8",count=428) for i in indices])
    if not np.isfinite(cols).all() or not np.array_equal(cols,np.rint(cols)):
        raise ValueError("noninteger selection mask")
    # The pairing table uses new pair IDs in each block. Link by
    # individual as in D1a, never by dropping a decimal digit.
    plan = manifest(z)
    by_subject = {(r.block,r.subjects):r.unit for r in plan if r.arm=="chain" and r.subjects}
    lines = z.read(BASE+"birdsExperimentalId.txt").decode().splitlines()[1:]
    pairs = {}
    for line in lines:
        g,number,left,right = line.split()
        g = int(g)
        pairs[int(number)] = g,by_subject[g,(left,right)]
    result = {}
    for g,k,t,v in cols.astype(int).T:
        b,u = pairs[k]
        if g!=b or not 1<=t<=12 or v not in (0,1) or (g,u,t) in result:
            raise ValueError("unrecognized flag")
        result[g,u,t] = int(v)
    return result


def selection(z):
    source = flags(z)
    with (OUT/"measures.csv").open(encoding="utf8") as f:
        rows = [r for r in csv.DictReader(f) if r["spec"]=="main" and
                r["arm"]=="chain" and int(r["block"])>1]
    out = []
    for rule in ("mean250","max250","max150","all"):
        for scope in ("all","last"):
            for block in range(2,6):
                count = Counter()
                for r in rows:
                    g,u,t = map(int,(r["block"],r["unit"],r["trial"]))
                    if g!=block or (scope=="last" and t!=12):
                        continue
                    a = {0:"drop",1:"keep",None:"absent"}[source.get((g,u,t))]
                    b = "keep" if eligible(r,rule) else "drop" if r["status"]=="ok" else "absent"
                    count[a+"_"+b] += 1
                labels = ("keep","drop","absent")
                out.append(dict(rule=rule,scope=scope,block=block,
                                **{a+"_"+b:count[a+"_"+b] for a in labels for b in labels}))
    return out



def borderline(z):
    """Isolate a disagreement in the shared masks, chosen after comparison."""
    plan = manifest(z)
    names = filenames(z,plan)
    r, = [r for r in plan if (r.arm,r.block,r.unit,r.trial)==("chain",5,4,7)]
    pair = []
    segments = []
    for k in r.keys():
        raw = z.read(names[k])
        segments.append(Track.parse(raw).trim())
        a = np.loadtxt(raw.splitlines(),delimiter=",")
        a = a[np.sort(np.unique(a[:,2],return_index=True)[1])]
        x = a[:,:2]
        pair.append(a[(norm(x-x[0])>.0025)&(norm(x-x[-1])>.0025)])
    x,y = pair
    _,u,v = np.intersect1d(x[:,2],y[:,2],return_indices=True)
    a = x[u,:2]
    b = y[v,:2]
    return dict(block=r.block,unit=r.unit,trial=r.trial,times=len(u),
                scaled_degrees=1.e5*norm(a-b).mean(),projected=norm(local(a)-local(b)).mean(),
                new_mask=separation(segments)[0])


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--path",type=Path,default=PATH)
    p.add_argument("--other",type=Path,default=SECOND)
    p.add_argument("--fetch-other",action="store_true")
    args = p.parse_args()
    verify(args.path)
    with ZipFile(args.path) as z:
        table(OUT/"flags.csv",selection(z))
        table(OUT/"boundary.csv",[borderline(z)])
        if args.fetch_other and not args.other.exists():
            fetch(args.other,url=SOURCE2,size=SIZE2,parts=PARTS2)
        verify(args.other,size=SIZE2,parts=PARTS2)
        with ZipFile(args.other) as z2:
            table(OUT/"archives.csv",[compare(z,z2)])
