"""Command-line entry points. All output is JSON unless a path is requested."""
from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from .chain import Chain
from .fate import FirstPassage
from .randomness import stream


def save(data, path: Path | None):
    content = json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False)
    if path is None:
        print(content)
    else:
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_text(content+"\n", encoding="utf8")


def network(args) -> dict:
    c = Chain.load(args.config)
    if args.scale:
        changes = {}
        for pair in args.scale:
            name, factor = pair.rsplit("=", 1)
            if name in changes:
                raise ValueError(f"repeated scale for {name}")
            changes[name] = float(factor)
        c = c.scale(changes)
    if args.mark is not None:
        if args.mark not in c.marks:
            raise ValueError(f"choose a mark from {list(c.marks)}")
        access = FirstPassage(c, c.marks[args.mark])
        c = access.conditioned() if args.conditional else access.tilt(args.odds)
    elif args.odds != 1 or args.conditional:
        raise ValueError("use --mark with --odds or --conditional")
    if args.command == "trace":
        run = c.sample(args.time, stream(args.seed, "chain"))
        return dict(schema="genesis.trace.1", seed=args.seed, mark=args.mark,
                    **c.explain(run))
    p = c.probabilities(args.time)
    return dict(schema="genesis.law.1", horizon=args.time, mark=args.mark,
                model=c.to_dict(), current=dict(zip(c.states, p.tolist())),
                first={m: asdict(FirstPassage(c, states).passage(args.time))
                       for m, states in c.marks.items()})


def local(args):
    from .cohorts import Cohorts
    from .policies import Habitat
    h=Habitat.load(args.config)
    return Cohorts(h, args.seed, args.worlds, args.arm).trace(args.steps, args.index)


def check_space(args):
    from .audit import audit_file
    return audit_file(json.loads(args.ledger.read_text(encoding="utf8")))


def spatial(args):
    from .space import run_config
    config = json.loads(args.config.read_text(encoding="utf8"))
    return run_config(config,args.seed,args.compact)


def equilibrium(args):
    from .policies import Habitat
    from .records import Register
    h=Habitat.load(args.config)
    model=Register(h.rule)
    best,fixed,rows=model.optima(args.points)
    return dict(schema="genesis.register.1",rule=asdict(h.rule),
                assumptions="Infinite, monomorphic, cue-only fallback, one context, no costs.",
                growth_optimum=asdict(best),residents=[asdict(z) for z in fixed],
                curve=[asdict(z) for z in rows])


def build_parser():
    parser = argparse.ArgumentParser(prog="genesis", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name, text in [("trace", "run an individual world with its event log"),
                       ("law", "solve for state probabilities and first passages")]:
        sub = commands.add_parser(name, help=text)
        sub.set_defaults(run=network)
        sub.add_argument("config", type=Path)
        sub.add_argument("--time", type=float, default=40., help="observation horizon")
        if name == "trace":
            sub.add_argument("--seed", type=int, default=5, help="non-negative integer")
        sub.add_argument("--scale", action="append", metavar="CAUSE=FACTOR",
                         help="repeat to rescale channels before stopping")
        sub.add_argument("--mark", help="stop on this named set of states")
        group = sub.add_mutually_exclusive_group()
        group.add_argument("--odds", type=float, default=1.,
                           help="multiply eventual hit odds, requires --mark")
        group.add_argument("--conditional", action="store_true",
                           help="condition on eventual hit, requires --mark")
        sub.add_argument("--out", type=Path, help="save JSON instead of printing")
    sub=commands.add_parser("cohorts",help="run a finite world and save the complete local ledger")
    sub.set_defaults(run=local)
    sub.add_argument("config",type=Path)
    sub.add_argument("--steps",type=int,default=300)
    sub.add_argument("--seed",type=int,default=5)
    sub.add_argument("--worlds",type=int,default=1,help="batch size for replay")
    sub.add_argument("--index",type=int,default=0,help="zero-based world in batch")
    sub.add_argument("--arm",default="main",help="label for demographic random streams")
    sub.add_argument("--out",type=Path,help="save JSON instead of printing")
    sub=commands.add_parser("register",help="solve the infinite limit using a habitat's rule only")
    sub.set_defaults(run=equilibrium)
    sub.add_argument("config",type=Path)
    sub.add_argument("--points",type=int,default=41)
    sub.add_argument("--out",type=Path)
    sub=commands.add_parser("space",help="simulate causal transport and retarded observation")
    sub.set_defaults(run=spatial)
    sub.add_argument("config",type=Path)
    sub.add_argument("--seed",type=int,default=5)
    sub.add_argument("--compact",action="store_true",help="omit individual event ledger and positions")
    sub.add_argument("--out",type=Path,help="save JSON instead of printing")
    sub=commands.add_parser("audit",help="check a saved noncompact space ledger")
    sub.set_defaults(run=check_space)
    sub.add_argument("ledger",type=Path)
    sub.add_argument("--out",type=Path)
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        save(args.run(args), args.out)
    except (ArithmeticError, OSError, ValueError, TypeError, KeyError, RuntimeError) as exc:
        parser.error(str(exc))
