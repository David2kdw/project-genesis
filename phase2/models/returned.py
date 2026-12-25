"""Adjacent names with no individually answerable requests (chapter 30).

Count ordered draws *without* replacement. Every returned letter concerns
a pair of consecutive ranks. There is no information in the order in which
the letters reach the desk. See results/returned/README.md.
"""
from fractions import Fraction
from math import comb, perm


def runs(villages: int, size: int, longest: int) -> list[int]:
    """For each length, how many words have no adjacent villagers in common?

    Inclusion-exclusion on bonds between consecutive appearances from the
    same village. Count arrangements of the unglued blocks by interleaving.
    Villages have equal size but names are distinct.
    """
    if min(villages, size) < 1 or not 0 <= longest <= villages*size:
        raise ValueError("invalid village counts or length")
    pieces = [(q, j, perm(size, q)*comb(q-1, j-1)*(-1)**(q-j))
              for q in range(1, min(size, longest)+1) for j in range(1, q+1)]
    totals = [1] + [0]*longest
    counts = {(0, 0): 1}
    for used in range(1, min(villages, longest)+1):
        new = {}
        for (length, blocks), count in counts.items():
            for q, j, weight in pieces:
                if length+q > longest:
                    break
                key = length+q, blocks+j
                new[key] = new.get(key, 0) + count*weight*comb(blocks+j, j)
        counts = new
        choices = comb(villages, used)
        for (length, _), count in counts.items():
            totals[length] += count*choices
    return totals


def avoid(total: int, used: int, specified: int) -> Fraction:
    """Given a uniform used-subset, probability it misses a specified set."""
    if not 0 <= used <= total or not 0 <= specified <= total:
        raise ValueError("invalid subsets")
    return Fraction(perm(total-used, specified), perm(total, specified))


def designs(k: int, longest: int):
    """Unconditional and selected segments, three designs of identical cost.

    Yields length, design, probability all letters are returned, probability
    that no pair inside the segment (adjacent or not) had ever been compared.
    Mesh averages over a fresh random job graph and a fresh permutation.
    """
    if k < 1 or k % 2 == 0 or longest < 2:
        raise ValueError("positive odd reference count and length >= 2 needed")
    v, size = (k+1)//2, 2*k
    n = v*size
    m = v*comb(size, 2)
    total = comb(n, 2)
    for length, count in enumerate(runs(v, size, longest)):
        if length < 2:
            continue
        words = perm(n, length)
        yield (length, "village", Fraction(count, words),
               Fraction(perm(v, length)*size**length, words))
        miss = avoid(n, k, length)
        yield length, "references", miss, miss
        yield length, "mesh", avoid(total, m, length-1), avoid(total, m, comb(length, 2))
