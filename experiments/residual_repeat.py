"""Investigate the three deliberately selected F5e grid discrepancies."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from time import monotonic

from .common import table, read
from .residual_runs import aggregate, design, draw, lib, BLOCK, CONFIG, OUT


def selection():
    main = read(CONFIG)
    for eta,op,n in [(4,"aligned",49152),(8,"fair",49152),(32,"fair",16384)]:
        levels = {name:[*main["levels"][name][:-1],n] for name in ("middle","fine")}
        levels["finer"] = [.01,.025,.01,.0000625,n]
        yield dict(eta=[eta],openings=[op],levels=levels,seed=738884401)


def run(workers):
    started = monotonic()
    lib()
    blocks = []
    rows = []
    with ProcessPoolExecutor(workers) as pool:
        for cfg in selection():
            jobs = [(spec,i) for spec in design(cfg) for i in range(0,spec[-1],BLOCK)]
            sample = []
            for i,z in enumerate(pool.map(draw,jobs),1):
                sample.append(z)
                if i%128==0:
                    print(cfg["eta"][0],i,len(jobs),round(monotonic()-started,1),flush=True)
            rows.extend(aggregate(cfg,sample))
            blocks.extend(sample)
    table(OUT/"repeat.csv",rows)
    table(OUT/"repeat_blocks.csv",blocks)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
