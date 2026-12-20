"""C5. Measure whole-process memory and phase timing in isolated interpreters."""
from __future__ import annotations

import argparse
import datetime
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

SOURCE = Path("configs/disk.json")
OUT = Path("results/disk")
SIZES = (10_000,100_000,1_000_000,10_000_000)


def benchmark(index):
    import resource
    import numpy as np
    import scipy
    from genesis.audit import audit
    from genesis.space import Dynamics,Disk,bank,simulate
    cfg = json.loads(SOURCE.read_text(encoding="utf8"))
    seed = 15000101+index
    n = SIZES[index]
    size = (n/cfg["disk"]["sites"])**(1/3)
    cfg["disk"]["sites"] = n
    for label in ("height","radius","radial_scale"):
        cfg["disk"][label] *= size
    observer = np.asarray(cfg["observer"])*size
    d = Dynamics.from_dict(cfg["dynamics"])
    times = {"start":time.monotonic()}
    cpu = time.process_time()
    sites = Disk(**cfg["disk"]).generate(seed)
    times["generate"] = time.monotonic()
    h = simulate(sites,d,bank(cfg["profiles"]),seed)
    times["events"] = time.monotonic()
    checked = audit(h)
    times["audit"] = time.monotonic()
    status = h.totals()
    outcomes = status.pop("outcomes")
    end = h.snapshot(d.horizon,observer)
    times["snapshot"] = time.monotonic()
    cpu = time.process_time()-cpu
    scale = 2**20 if sys.platform=="darwin" else 1024.
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/scale
    phases = tuple(times)
    result = dict(seed=seed,scale=size,**status,**{x:outcomes.get(x,0)
                  for x in ("busy","unreachable","refractory","flight")},
                  flights=checked["flights"],max_error=checked["max_distance_error"],
                  visible=end["visible"],visible_but_empty=end["visible_but_empty"])
    meta = dict(seed=seed,sites=n,cpu_seconds=cpu,peak_rss_mib=peak,
                wall_seconds=times["snapshot"]-times["start"],
                phases_seconds={k:times[k]-times[phases[j]] for j,k in enumerate(phases[1:])},
                python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                platform=sys.platform,arch=platform.machine(),
                utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    return result,meta


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index",type=int,choices=range(len(SIZES)))
    parser.add_argument("--profile",type=Path,default=Path(".build/disk-profile.json"))
    args = parser.parse_args()
    if args.index is not None:
        print(json.dumps(benchmark(args.index)))
        return
    rows,timing = [],[]
    for i,n in enumerate(SIZES):
        print("starting",n,flush=True)
        command = [sys.executable,"-m","experiments.disk_bench","--index",str(i)]
        run = subprocess.run(command,check=True,capture_output=True,text=True,
                             env={**os.environ,"OPENBLAS_NUM_THREADS":"1"})
        row,meta = json.loads(run.stdout)
        print(row,meta,flush=True)
        rows.append(row)
        timing.append(meta)
    from .common import table
    table(OUT/"benchmark.csv",rows)
    args.profile.parent.mkdir(parents=True,exist_ok=True)
    args.profile.write_text(json.dumps(timing,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    main()
