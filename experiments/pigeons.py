"""D1. Optional, verified input from Valentini et al., 2021 (CC BY 4.0).

https://doi.org/10.6084/m9.figshare.14043362.v1
A complete figshare.zip also works. Only requested byte ranges are checked.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import time
from urllib.request import Request, urlopen
from zipfile import ZipFile

PATH = Path(".local/flights.sparse")
SIZE = 1231215640
URL = "https://ndownloader.figshare.com/files/31043605"
BASE = "figshare/data/"
RAW = BASE + "raw/"
# Half-open offsets for two mapping tables and a selection mask,
# followed by raw data, third map
# and ZIP central directory. No need for a 1.23 GB download. No extraction.
PARTS = (
    (738637,738789,"f8e080e139fe6e19b95cb5d515a39d941c6e7789f4a36fbc1c1f18d88e4d3a7b"),
    (38100559,38101419,"5605ded9b0676f4e95448f84ad8ea09e5334e969351c41998174614683fcb4f8"),
    (1002073485,1002073616,"c893ac5c6801e51f6ea8fc553717be9aaf714e0844928ea1e0b6a7d60b2b249b"),
    (1041122989,SIZE,"5fa11d50d161ddd4cad1f9679e9bacb4c1cb7ab6c39c0eaa1c8f75b77385aae6"),
)


def verify(path=PATH,*,size=SIZE,parts=PARTS):
    """The digest is of each needed segment, not the unrequested remainder."""
    path = Path(path)
    if path.stat().st_size != size:
        raise ValueError("wrong archive size")
    with path.open("rb") as f:
        for a,b,want in parts:
            f.seek(a)
            left = b-a
            h = sha256()
            while left:
                block = f.read(min(left,1024**2))
                if not block:
                    raise ValueError("incomplete archive")
                h.update(block)
                left -= len(block)
            if h.hexdigest()!=want:
                raise ValueError(f"unexpected data at offset {a}. Check the version.")


def fetch(path=PATH,*,url=URL,size=SIZE,parts=PARTS):
    """Optional serial transfer, no access by default. Retry only by hand."""
    path = Path(path)
    if path.exists():
        raise FileExistsError(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp = path.with_suffix(path.suffix+".part")
    step = 10_000_000
    with tmp.open("xb") as dest:
        dest.truncate(size)
        for low,high,_ in parts:
            dest.seek(low)
            for start in range(low,high,step):
                end = min(start+step,high)
                section = f"{start}-{end-1}"
                print("Fetching",section,flush=True)
                request = Request(url,headers={
                    "User-Agent":"ProjectGenesis-EvidenceMap/1.0 (academic research)",
                    "Range":f"bytes={section}","Accept-Encoding":"identity"})
                with urlopen(request,timeout=90) as response:
                    if (response.status!=206 or
                            response.headers.get("Content-Range")!=f"bytes {section}/{size}"):
                        raise ValueError("server did not return the requested range")
                    data = response.read(end-start+1)
                    if len(data)!=end-start:
                        raise ValueError("incomplete segment")
                dest.write(data)
                if end!=size:
                    time.sleep(5)
    verify(tmp,size=size,parts=parts)
    tmp.rename(path)


@dataclass(frozen=True)
class Release:
    arm: str
    unit: int
    block: int
    trial: int
    subjects: tuple[str,...]

    def keys(self):
        gen = self.arm=="chain"
        tag = f"Gen{self.block}" if gen else self.arm
        release = self.trial if gen else (self.block-1)*12+self.trial
        return [(tag.upper(),bird,release) for bird in self.subjects]


def manifest(z):
    """Resolve chain identity through actual continued membership."""
    def rows(tag):
        text = z.read(BASE+"birds"+tag+"Id.txt").decode("ascii")
        return [tuple(x.upper().split()) for x in text.splitlines()[1:] if x.strip()]

    mapping = {}
    for arm,tag in (("solo","Solo"),("pair","FixedPairs")):
        for unit,subjects in enumerate(rows(tag),1):
            for block in range(1,6):
                mapping[arm,unit,block] = subjects

    links = {}
    for g,idx,old,new in rows("Experimental"):
        b = int(g)
        if b==2:
            unit = int(idx)
            if old in links or ("chain",unit,1) in mapping:
                raise ValueError("duplicate starting unit")
            mapping["chain",unit,1] = (old,)
            links[old] = (unit,1)
        unit,prior = links[old]
        if b!=prior+1 or new in links or ("chain",unit,b) in mapping:
            raise ValueError("broken chain")
        mapping["chain",unit,b] = (old,new)
        links[new] = (unit,b)
    ids = set()
    for (arm,unit,b),subjects in mapping.items():
        if b==1 or arm=="chain":
            if subjects[-1] in ids:
                raise ValueError("unexpected reuse of identifier")
            ids.add(subjects[-1])
            if b==1 and arm=="pair":
                if subjects[0] in ids:
                    raise ValueError("unexpected reuse of identifier")
                ids.add(subjects[0])
    # Include a row for each of the 10 original planned units per arm.
    out = []
    for arm in ("chain","solo","pair"):
        for i in range(1,11):
            for b in range(1,6):
                for j in range(1,13):
                    out.append(Release(arm,i,b,j,mapping.get((arm,i,b),())))
    return out


def filenames(z,plan):
    """Bind normalized members and reject any unexpected track."""
    valid = [key for item in plan for key in item.keys()]
    if len(valid)!=len(set(valid)):
        raise ValueError("same individual recording assigned more than once")
    keys = set(valid)
    out = {}
    for v in z.infolist():
        if not v.filename.startswith(RAW) or not v.filename.lower().endswith(".csv"):
            continue
        if v.file_size>3_000_000:
            raise ValueError("unexpected member size")
        s = v.filename[len(RAW):].upper()
        if not s.endswith("_BARE.CSV"):
            raise ValueError(s)
        tag,rest = s.removesuffix("_BARE.CSV").split("_",1)
        bird,rel = rest.rsplit("_",1)
        if bird=="A32_9":
            bird = "A32_09"
        key = tag,bird,int(rel)
        if key in out or key not in keys:
            raise ValueError(f"unexpected or repeated release {s}")
        out[key] = v.filename
    if len(out)!=2175:
        raise ValueError("unexpected number of recorded tracks")
    return out


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--path",type=Path,default=PATH)
    p.add_argument("--fetch",action="store_true",help="use the public Figshare file when absent")
    args = p.parse_args()
    if args.fetch and not args.path.exists():
        fetch(args.path)
    verify(args.path)
    with ZipFile(args.path) as archive:
        plan = manifest(archive)
        found = filenames(archive,plan)
        for arm in ("chain","solo","pair"):
            keys = [k for r in plan if r.arm==arm for k in r.keys()]
            print(arm,len({k[1] for k in keys}),"IDs",len(keys),"mapped flights",
                  sum(k in found for k in keys),"raw files")
