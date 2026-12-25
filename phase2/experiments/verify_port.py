"""Standalone integer audit of witness.csv. Only the Python standard library."""
import argparse
import csv
from pathlib import Path

FILE = Path(__file__).resolve().parents[1] / 'results' / 'bowls' / 'witness.csv'


def require(truth):
    if not truth:
        raise ValueError("calendar, roster or price check failed")


def verify(path=FILE):
    days = [(a, b, 98-a-b) for a in range(99) for b in range(99-a)]
    size = len(days)
    index = {x: j for j, x in enumerate(days)}
    with Path(path).open() as fh:
        table = [{k: int(v) for k, v in row.items()} for row in csv.DictReader(fh)]
    require([r["day"] for r in table] == list(range(size)))
    source = []
    for site in (0, 2):
        p = [r[f"perm{site}"] for r in table]
        require(sorted(p) == list(range(size)))
        f = [None]*size
        for j, x in enumerate(days):
            if min(x) == 0:
                require(p[j] == j)
            y = list(x)
            if y[site]:
                y[site] -= 1
                y[(site+1) % 3] += 1
            f[p[j]] = p[index[tuple(y)]]
        source.append(f)
    answer = {}
    for mode, weight, fee in (("open", 9901, 1), ("cap", 1, 12)):
        active = [row[mode+"_slots"] for row in table]
        require(all(0 <= v <= 3 for v in active))
        price = [[r[mode+key] for r in table] for key in ("_price0", "_price2", "_hub")]
        score = transfers = upper = 0
        net = [0]*size
        for site in (0, 1):
            bal = [0]*size
            for end, start in enumerate(source[site]):
                v, h = price[site], price[2]
                upper += max(0, weight + v[end]-v[start])
                upper += max(0, -fee + h[end]-v[end])
                upper += max(0, v[start]-h[start])
                if active[end] & (1 << site):
                    score += 1
                    bal[start] -= 1
                    bal[end] += 1
            transfers += sum(max(0, surplus) for surplus in bal)
            net = [x+y for x, y in zip(net, bal, strict=True)]
        require(not any(net))
        require(weight*score-fee*transfers == upper)
        # PM reverses all non-loops, has the same number of loops.
        answer[mode] = (2*score, 2*transfers, 2*upper)
    require(answer["cap"][1] == 392)
    return answer


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness", type=Path, nargs="?", default=FILE)
    print(verify(parser.parse_args().witness))
