"""Standalone integer audit of both half-days in witness.csv. Standard library only."""
import argparse
import csv
from pathlib import Path

FILE = Path(__file__).resolve().parents[1] / 'results' / 'bowls' / 'witness.csv'


def require(truth):
    if not truth:
        raise ValueError("calendar, roster or price check failed")


def calendars(table):
    """For each ship reconstruct the two maps from teaching day to learning day."""
    days = [(a, b, 98-a-b) for a in range(99) for b in range(99-a)]
    size = len(days)
    index = {x: j for j, x in enumerate(days)}
    require([r["day"] for r in table] == list(range(size)))
    halves = ([], [])
    for site in (0, 2):
        p = [r[f"perm{site}"] for r in table]
        require(sorted(p) == list(range(size)))
        for t in (0, 1):
            source = [None]*size
            take, give = (site, (site+1) % 3)[::1-2*t]
            for j, x in enumerate(days):
                if min(x) == 0:
                    require(p[j] == j)
                y = list(x)
                if y[take]:
                    y[take] -= 1
                    y[give] += 1
                source[p[j]] = p[index[tuple(y)]]
            halves[t].append(source)
    return halves


def reverse_roster(am, pm, active):
    """Move each selected nonloop to its reverse. Always take stationary lessons."""
    out = [0]*len(active)
    for i, (before, after) in enumerate(zip(am, pm, strict=True)):
        bit = 1 << i
        stationary = 0
        for end, start in enumerate(before):
            if start == end:
                require(active[end] & bit)
                stationary += 1
            else:
                require(after[start] == end)
                if active[end] & bit:
                    out[start] |= bit
        for end, start in enumerate(after):
            if start == end:
                out[end] |= bit
                stationary -= 1
            else:
                require(before[start] == end)
        require(stationary == 0)
    return out


def roster_score(sources, active):
    require(all(0 <= v <= 3 for v in active))
    score = 0
    sent = []
    net = [0]*len(active)
    for site, source in enumerate(sources):
        bal = [0]*len(active)
        for end, start in enumerate(source):
            if active[end] & (1 << site):
                score += 1
                bal[start] -= 1
                bal[end] += 1
        sent.append(sum(max(0, surplus) for surplus in bal))
        net = [x+y for x, y in zip(net, bal, strict=True)]
    require(not any(net))
    return score, sent


def price_bound(sources, price, weight, fee):
    upper = 0
    for site, source in enumerate(sources):
        v, h = price[site], price[2]
        for end, start in enumerate(source):
            # A departure per teacher, an arrival per student.
            upper += max(0, weight + v[end]-v[start])
            upper += max(0, -fee + h[end]-v[end])
            upper += max(0, v[start]-h[start])
    return upper


def price_pair(price, fee):
    """Clip ship prices into [hub-fee, hub], then reflect within the new interval."""
    hub = price[2]
    am = [[max(h-fee, min(v, h)) for v, h in zip(ship, hub, strict=True)]
          for ship in price[:2]]
    pm = [[-fee-v for v in ship] for ship in am]
    return am + [hub], pm + [[-h for h in hub]]


def verify(path=FILE, *, audit=None):
    with Path(path).open() as fh:
        table = [{k: int(v) for k, v in row.items()} for row in csv.DictReader(fh)]
    am, pm = calendars(table)
    answer = {}
    for mode, weight, fee in (("open", 9901, 1), ("cap", 1, 12)):
        active = [row[mode+"_slots"] for row in table]
        price = [[r[mode+key] for r in table] for key in ("_price0", "_price2", "_hub")]
        score, sent = roster_score(am, active)
        upper = price_bound(am, price, weight, fee)
        require(weight*score-fee*sum(sent) == upper)

        reverse = reverse_roster(am, pm, active)
        after, returned = roster_score(pm, reverse)
        require(after == score and returned == sent[::-1])
        am_price, pm_price = price_pair(price, fee)
        require(price_bound(am, am_price, weight, fee) == upper)
        bound = price_bound(pm, pm_price, weight, fee)
        require(weight*after-fee*sum(returned) == bound == upper)
        if audit is not None:
            wrong = [[-x for x in row] for row in price]
            audit[mode] = dict(am=upper, pm=bound, pm_sign_only=price_bound(pm, wrong, weight, fee),
                               sent_am=sent, sent_pm=returned)
        answer[mode] = (score+after, sum(sent)+sum(returned), upper+bound)
    require(answer["cap"][1] == 392)
    return answer


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness", type=Path, nargs="?", default=FILE)
    parser.add_argument("--audit", action="store_true", help="Show AM, PM and naive sign-only bounds")
    args = parser.parse_args()
    extra = {} if args.audit else None
    print(verify(args.witness, audit=extra))
    if extra is not None:
        print(extra)
