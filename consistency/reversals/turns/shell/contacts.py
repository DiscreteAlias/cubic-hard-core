"""The full five-site shell, conditional prefix counts and outward grid limits."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise ArithmeticError("enable assertions")

geo = run_path(str(Path(__file__).resolve().parents[1] / "geometry" / "verify.py"))
D, ORDER, points, neighbors, dirs, advance, FRAME, add = [
    geo[key] for key in ("D", "ORDER", "points", "neighbors", "directions", "advance", "FRAME", "add")]


@cache
def exponential(j):
    assert 0 <= j <= 555
    term = lower = F(1)
    for k in range(1, 25):
        term *= F(j, 200*k)
        lower += term
    return lower, lower+term/7  # remaining ratios below 1/8


@cache
def upper(a):
    left, right = 0, 555
    while left+1 < right:
        mid = (left+right)//2
        if exponential(mid)[0] >= a:
            right = mid
        else:
            left = mid
    assert exponential(right)[0] >= a
    return right


def free_counts(exits):
    return [sum(2**(5-len(set().union(*chosen)))
                for d in range(5-a) for chosen in combinations(exits[a:], d))
            for a in range(5)]


def catalog():
    for ell, hole in product(range(1, 5), range(5)):
        arms = [int(j) for j in ORDER[ell] if int(j) != hole]
        shells = {s for mask in geo["claimed"](ell, hole)
                  for s in combinations(sorted(points(mask)), 5)}
        for shell in sorted(shells):
            exits = [neighbors(D[j]) & set(shell) for j in arms]
            total = sum(map(len, exits))
            if total < 9:
                continue
            assert total in (9, 10)
            tag = 3 if total == 10 else 2
            i = k = m = -1
            for pos, e in enumerate(exits):
                if len(e) != 1 or not arms[pos]:
                    continue
                js = [a for a, f in enumerate(exits) if a != pos and f & e]
                if not js:
                    continue
                assert tag == 2
                i = pos
                k, = js
                tag = 1
                if k > i+1 and any(f-set.union(*exits[k:]) for f in exits[i+1:k]):
                    assert k == i+2
                    m = i+1
                    tag = 0
            yield tag, ell, hole, arms, exits, i, k, m


def encode(entry):
    tag, ell, hole, arms, exits, i, k, m = entry
    col = free_counts(exits)
    assert exponential((195, 195, 183, 162)[tag])[1] <= F(col[0], col[4])
    masks, high = [0]*5, [0]*5
    special = -1
    for a, j in enumerate(arms):
        for b, d in enumerate(dirs(advance(FRAME, ell, j))):
            p = add(D[j], d)
            if p in exits[a]:
                masks[j] |= 1 << b
                if a == m and p in exits[k]:
                    assert special < 0
                    special = b
        assert masks[j].bit_count() == len(exits[a])
        high[j] = upper(F(col[a+1], col[a]-col[a+1]))
        assert 6*len(exits[a]) < high[j] <= min(139*len(exits[a]), 555)
    assert (special >= 0) == (tag == 0)
    labels = [arms[t] if t >= 0 else -1 for t in (i, k, m)]
    return tag, ell, hole, *masks, *labels, *high, special


if __name__ == "__main__":
    data = [encode(row) for row in catalog()]
    assert len(set(data)) == len(data) == 698
    assert Counter(c[0] for c in data) == {0: 34, 1: 332, 2: 316, 3: 16}
    for row in data:
        print(*row)
