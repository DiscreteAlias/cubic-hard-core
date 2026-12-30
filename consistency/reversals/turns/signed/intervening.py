"""Exact checks for the named intervening arm in the five-site exceptions."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise ArithmeticError("enable assertions")

# Use the same maximal masks as the five-site census.
geo = run_path(str(Path(__file__).resolve().parents[1] / "geometry" / "verify.py"))
DIRECTIONS, ORDER, points, neighbors = (geo[k] for k in ("D", "ORDER", "points", "neighbors"))


def census():
    counts = Counter()
    for label, hole in product(range(1, 5), range(5)):
        arms = [DIRECTIONS[int(t)] for t in ORDER[label] if int(t) != hole]
        shells = {s for mask in geo["claimed"](label, hole)
                  for s in combinations(sorted(points(mask)), 5)}
        for shell in sorted(shells):
            exits = [neighbors(a).intersection(shell) for a in arms]
            if sum(map(len, exits)) < 9:
                continue
            for i in range(4):
                if len(exits[i]) != 1 or arms[i] == DIRECTIONS[0]:
                    continue
                x, = exits[i]
                others = [k for k in range(4) if k != i and x in exits[k]]
                if not others:
                    continue
                k, = others
                if k <= i+1:
                    continue
                retained = set.union(*exits[k:])
                if not any(exits[j]-retained for j in range(i+1, k)):
                    continue
                assert k == i+2
                m = i+1
                assert len(exits[m] & exits[k]) == 1 and x not in exits[m]
                counts[len(exits[k]), len(exits[m])] += 1
    assert counts == {(3, 3): 18, (3, 2): 10, (4, 2): 6}
    return counts


def bounds(dk, dm, c, C, A):
    D, b = 2**(dk-1), F(1, 2**dm)
    U, J, B = F(D, 2*D+1), F(D, 2*D+2), 2*b
    assert c == 2*(D+U)/((1+b)*(2-U))
    # Two endpoints and the crossing of the lower lines for Z*s.
    assert C > 1 and C*(U-J) <= 2-U
    V = D/(2*D+1-2*(D+1)*B)
    assert V > 0
    # Z(2+Z) - V(1-Z)[(C+1+B/2)Z-CB] has no real roots.
    a = 1+V*(C+1+B/2)
    d = 2-V*(C+1+B/2+C*B)
    e = V*C*B
    assert a > 0 and d*d-4*a*e < 0
    L = 1/B
    W = 17*(1+L+L/16)
    assert 2*(1+2*L) <= W
    assert (W*(1+F(D, 2))+U)/(2-U) <= A
    print((dk, dm), "c", c, "C", C, "A", A, "discriminant", d*d-4*a*e)


if __name__ == "__main__":
    print("Exceptional cases by (d_k,d_m)", sorted(census().items()))
    bounds(3, 3, F(320, 63), F(27, 2), 173)
    bounds(3, 2, F(32, 7), 26, 103)
    bounds(4, 2, F(576, 65), 26, 174)
    print("Named intervening-arm checks PASS")
