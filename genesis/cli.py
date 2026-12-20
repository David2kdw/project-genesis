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
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        save(args.run(args), args.out)
    except (ArithmeticError, OSError, ValueError, TypeError, KeyError, RuntimeError) as exc:
        parser.error(str(exc))
