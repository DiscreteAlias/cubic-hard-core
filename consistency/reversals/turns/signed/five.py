"""Classify the first possible five-site shell with a one-exit turn."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise ArithmeticError("enable assertions")

geo = run_path(str(Path(__file__).resolve().parents[1] / "geometry" / "verify.py"))
D, ORDER, O = (geo[k] for k in ("D", "ORDER", "O"))
neighbors, norm, add, mul = (geo[k] for k in ("neighbors", "norm", "add", "mul"))
points, history = (geo[k] for k in ("points", "history"))


def ray(p, e):
    assert norm(p) == 2 and norm(add(p, e)) == 3
    return {add(p, mul(j, e)) for j in range(1, 11)}


def witness(label, arms, sites, x, candidates):
    core = {O, *arms, *sites}
    for r, a in candidates:
        field = ray(r, a)
        if any((neighbors(v) & core) - {r} for v in field):
            continue
        for d in arms:
            if x not in neighbors(d):
                continue
            tail = ray(x, d)
            if any((neighbors(v) & core) - {x} for v in tail):
                continue
            if field & tail or any(neighbors(v) & tail for v in field):
                continue
            for p in product(range(5), repeat=3):
                gone = history((0, *p, label), True)
                if gone is None or gone & (core | field | tail):
                    continue
                # Earlier siblings leave all exits of the next arm intact.
                seen = set()
                for b in arms:
                    assert (neighbors(b) & ((core | field | tail) - seen - {O})) == sites & neighbors(b)
                    seen.add(b)
                return True
    return False


def check():
    geo["classify"]()
    incoming, counts, degrees = Counter(), Counter(), Counter()
    for label, hole in product(range(1, 5), range(5)):
        arms = [D[int(s)] for s in ORDER[label] if int(s) != hole]
        # Enumerate the five-site subsets of the certified maximal masks.
        shells = {tuple(s) for m in geo["claimed"](label, hole)
                  for s in combinations(sorted(points(m)), 5)}
        for shell in sorted(shells):
            sites = set(shell)
            exits = {a: neighbors(a) & sites for a in arms}
            total = sum(map(len, exits.values()))
            if total < 9:
                continue
            for pos, i in enumerate(arms):
                if i == D[0] or len(exits[i]) != 1:
                    continue
                x, = exits[i]
                other = (set(arms) & neighbors(x)) - {i}
                if not other:
                    continue
                k, = other
                triangle = set(arms) - {i}
                assert total == 9 and all(len(exits[a] & exits[b]) == 1
                                          for a, b in combinations(triangle, 2))
                pattern = tuple(sorted(map(len, exits.values())))
                assert pattern in {(1, 2, 2, 4), (1, 2, 3, 3)}
                incoming[label] += 1
                degrees[pattern] += 1
                j = arms.index(k)
                if j < pos:
                    counts["earlier"] += 1
                elif j == pos+1:
                    counts["next"] += 1
                else:
                    retained = set().union(*(exits[a] for a in arms[j:]))
                    candidates = [(p, a) for a in arms[pos+1:j]
                                  for p in sorted(exits[a] - retained)]
                    if candidates:
                        assert witness(label, arms, sites, x, candidates)
                        counts["cut"] += 1
                    else:
                        assert (pos, j) == (0, 2)
                        _, m, _, n = arms
                        assert exits[m] <= retained and len(exits[m]) == 2
                        assert (len(exits[k]), len(exits[n])) in {(3, 3), (4, 2)}
                        counts["covered"] += 1
    assert incoming == {1: 80, 2: 94, 3: 96, 4: 96}
    assert degrees == {(1, 2, 2, 4): 108, (1, 2, 3, 3): 258}
    assert counts == dict(earlier=262, next=63, covered=7, cut=34)
    for j, h in ((3, 3), (4, 2)):
        a, b = F(1, 1+2**(j-1)), F(1, 1+2**(h-1))
        assert a+b >= F(2, 5) and a*b >= F(1, 27)
    B = 27*(16+F(1, 16)+2-F(2, 5))
    q = F(8, 17)
    factor = F(32, 33)*(16 + q*F(4, 5)*(16+B))/(2-q)
    assert factor == F(32, 33)*(F(17, 26)*16 + F(16, 65)*(16+B)) < 128
    assert min(F(17, 642), F(149, 2176)) > F(1, 128)
    print("Upper multiplier on seven retained cases", factor)
    print("Five-site one-exit events by incoming symbol", sorted(incoming.items()))
    print("By arm degrees", sorted(degrees.items()))
    print("By relative position and contacts", sorted(counts.items()))
    print("332 comparisons and 34 induced constructions PASS")


if __name__ == "__main__":
    check()
