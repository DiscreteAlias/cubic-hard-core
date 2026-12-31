"""Enumerate the possible nine-path sources with a chargeable route."""
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
import sys

if not __debug__:
    raise ArithmeticError("run with assertions enabled")
g = run_path(str(Path(__file__).resolve().parents[1] / "geometry" / "verify.py"))


@cache
def exponential(j):
    """Enclose exp(j/200). After term 40 the ratio is below 1/11."""
    assert 0 <= j <= 695
    term = total = F(1)
    for k in range(1, 41):
        term *= F(j, 200*k)
        total += term
    return total, total + term/10


@cache
def indices(x):
    """Floor and ceiling of 200 log x with exact comparisons."""
    if x == 1:
        return 0, 0
    lo, hi = 0, 695
    while hi-lo > 1:
        m = (lo+hi)//2
        if exponential(m)[1] < x:
            lo = m
        else:
            hi = m
    assert exponential(lo)[1] < x < exponential(hi)[0]
    return lo, hi


def counts(mask, order):
    shell = [g["TOUCH"][j] & mask for j in order]

    def weight(occupied):
        blocked = 0
        for sites in occupied:
            blocked |= sites
        return 1 << (mask.bit_count()-blocked.bit_count())

    return [sum(weight(c) for d in range(5-i) for c in combinations(shell[i:], d))
            for i in range(5)]


def catalog():
    sites, routes = Counter(), Counter()
    for ell, hole in product(range(1, 5), range(5)):
        arms = [int(j) for j in g["ORDER"][ell] if int(j) != hole]
        edges = {}
        shared = {}
        for j in arms:
            frame = g["advance"](g["FRAME"], ell, j)
            edges[j] = [g["bits"]({g["add"](g["D"][j], x)})
                        for x in g["directions"](frame)]
            assert sum(edges[j]) == g["TOUCH"][j]
            other = 0
            for k in arms:
                if k != j:
                    other |= g["TOUCH"][k]
            shared[j] = other & g["TOUCH"][j]
        seen = set()
        for top in sorted(g["claimed"](ell, hole)):
            for mask in g["subsets"](top):
                n = mask.bit_count()
                if not 6 <= n <= 9 or mask in seen:
                    continue
                seen.add(mask)
                exits = [0]*5
                for j in arms:
                    exits[j] = sum(1 << k for k, bit in enumerate(edges[j]) if mask & bit)
                if sum(x.bit_count() for x in exits) != 9:
                    continue
                r = 0
                for j in arms:
                    d = exits[j].bit_count()
                    blocked = (j == 1 and exits[j] & 1) or (j == 3 and exits[j] & 8)
                    if j and (d < 3 or (d == 3 and not blocked)):
                        r += (mask & shared[j]).bit_count()
                if not r:
                    continue
                sites[n] += 1
                routes[n] += r
                z = counts(mask, arms)
                first = indices(F(z[0], z[4]))[0]
                assert 161 <= first <= 555
                # Record the optional ordered arm limits for future fits.
                upper = [0]*5
                for i, j in enumerate(arms):
                    upper[j] = indices(F(z[i+1], z[i]-z[i+1]))[1]
                    assert 0 <= upper[j] <= min(139*exits[j].bit_count(), 694)
                yield ell, hole, mask, first, *exits, *upper
    assert sites == {6: 11043, 7: 15321, 8: 2101}
    assert routes == {6: 38742, 7: 34922, 8: 2735}


if __name__ == "__main__":
    with redirect_stdout(sys.stderr):
        g["classify"]()
    q, rho, c = F(999940, 10**6), F(999850, 10**6), F(200003, 200000)
    assert rho*c*c < q*q
    assert 40*q.numerator**61480 < q.denominator**61480
    rows = list(catalog())
    assert len(rows) == len(set(row[:3] for row in rows)) == 28465
    for row in rows:
        print(*row)
