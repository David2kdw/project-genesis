"""I4n. Extra first-hit witnesses on the grid between the two powers."""
from .common import table
from .visit_crossover import search, OUT


def main():
    decisions,targets = [],[]
    for j in range(17):
        b = 2**21+j*2**17
        n,w = search(b,tol=.000025)
        decisions.extend(dict(budget=b,date=i,reach=u) for i,u in enumerate(n,1))
        targets.extend(w)
        print(b,len(n),len(w),flush=True)
    table(OUT/"turn_decisions.csv",decisions)
    table(OUT/"turn_witnesses.csv",targets)


if __name__=="__main__":
    main()
