"""Space history interchange. JSON for small traces, typed NPZ for larger ones."""
from __future__ import annotations

from dataclasses import asdict,astuple
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import BadZipFile

import numpy as np

from .audit import restore
from .geometry import Sites
from .profiles import Profile
from .space import Attempt,Dynamics,Episode,History,describe

KINDS = ("anchor","origin","relay")
OUTCOMES = ("flight","unreachable","accepted","busy","refractory")
EPISODE = np.dtype([("site","<i8"),("ordinal","<i8"),("profile","<i8"),
                    ("start","<f8"),("stop","<f8"),("parent","<i8"),
                    ("root","<i8"),("depth","<i8"),("via","<i8")])
ATTEMPT = np.dtype([("kind","u1"),("parent","<i8"),("target","<i8"),
                    ("depart","<f8"),("arrival","<f8"),("outcome","u1"),
                    ("child","<i8"),("blocked_by","<i8")])
FIELDS = ("header","position","velocity","episodes","attempts")


def save_npz(path: Path,history: History,config: dict):
    """Write a self-contained record. No object arrays or Python pickles."""
    path = Path(path)
    if path.suffix.lower()!=".npz":
        raise ValueError("use .npz for compressed space records")
    h = history
    if h.dynamics!=Dynamics.from_dict(config["dynamics"]):
        raise ValueError("wrong dynamics for this record")
    info = dict(**describe(h,config),storage="genesis.npz.1",
                profiles=[asdict(p) for p in h.profiles])
    meta = json.dumps(info,ensure_ascii=False,allow_nan=False).encode("utf8")
    def attempts():
        for a in h.attempts:
            yield (KINDS.index(a.kind),a.parent,a.target,a.depart,
                   np.nan if a.arrival is None else a.arrival,
                   OUTCOMES.index(a.outcome),a.child,a.blocked_by)
    events = np.fromiter((astuple(e) for e in h.episodes),EPISODE,count=len(h.episodes))
    moves = np.fromiter(attempts(),ATTEMPT,count=len(h.attempts))
    path.parent.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=path.parent) as temp:
        tmp = Path(temp)/"record.npz"
        np.savez_compressed(tmp,header=np.frombuffer(meta,dtype="u1"),
                            position=h.sites.position,velocity=h.sites.velocity,
                            episodes=events,attempts=moves)
        tmp.replace(path)
    return info


def load_npz(path: Path) -> tuple[History,dict]:
    """Read numeric arrays and an embedded UTF-8 header."""
    try:
        with np.load(path,allow_pickle=False) as data:
            if sorted(data.files)!=sorted(FIELDS):
                raise ValueError("unexpected archive members")
            header = data["header"]
            if header.dtype!=np.uint8 or header.ndim!=1:
                raise ValueError("invalid header")
            info = json.loads(header.tobytes().decode("utf8"))
            if info.get("storage")!="genesis.npz.1" or info.get("schema")!="genesis.space.1":
                raise ValueError("incompatible version of the history archive")
            sites = Sites(data["position"],data["velocity"])
            e,a = data["episodes"],data["attempts"]
            if (e.dtype!=EPISODE or a.dtype!=ATTEMPT or e.ndim!=1 or a.ndim!=1
                    or np.any(a["kind"]>=len(KINDS)) or np.any(a["outcome"]>=len(OUTCOMES))):
                raise ValueError("invalid event tables")
    except (BadZipFile,UnicodeError,EOFError,TypeError,AttributeError) as err:
        raise ValueError("invalid or incomplete NPZ history") from err
    profiles = tuple(Profile.from_dict(z) for z in info["profiles"])
    dynamics = Dynamics.from_dict(info["config"]["dynamics"])
    history = History(sites,dynamics,profiles,info["seed"],
                      [Episode(*z) for z in e.tolist()],[])
    for kind,parent,target,start,end,status,child,blocker in a.tolist():
        history.attempts.append(Attempt(KINDS[kind],parent,target,start,
                                       None if np.isnan(end) else end,
                                       OUTCOMES[status],child,blocker))
    return history,info


def load_record(path: Path) -> tuple[History,dict]:
    path = Path(path)
    if path.suffix.lower()==".npz":
        return load_npz(path)
    data = json.loads(path.read_text(encoding="utf8"))
    if not all(key in data for key in ("position","velocity","profiles","episodes","attempts")):
        raise ValueError("use a complete space ledger, compact output lacks individual histories")
    h = restore(data)
    info = {k:v for k,v in data.items() if k not in FIELDS}
    return h,info
