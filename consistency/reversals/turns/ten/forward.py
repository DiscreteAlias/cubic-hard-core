"""Reconstruct the nine-path comparisons without importing the catalog generator."""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from sys import argv

if not __debug__:
    raise ArithmeticError("use assertions")
root = Path(__file__).resolve().parents[1]
g = run_path(str(root / "signed" / "review" / "reconstruct.py"))
axes = g["X"], g["Y"], g["Z"]
arms, history, order, symbols, advance, norm, distance, add = [
    g[k] for k in ("arms", "history", "order", "symbols", "advance", "norm",
                   "distance", "add")]


@cache
def exponential(k):
    # 1+x <= exp(x) <= 1/(1-x), followed by 32 outward squarings.
    assert 0 <= k <= 695
    b, d = 1 << 96, 200 << 32
    lo = b+b*k//d
    hi = (b*d+d-k-1)//(d-k)
    for _ in range(32):
        lo, hi = lo*lo//b, (hi*hi+b-1)//b
    return Fraction(lo, b), Fraction(hi, b)


@cache
def partition(touches):
    # Fix occupied shell sites first. Every remaining arm is independently free.
    z = [0]*5
    for chosen in range(1 << len(touches)):
        forbidden = 0
        for j, mask in enumerate(touches):
            if (chosen >> j) & 1:
                forbidden |= mask
        for i in range(5):
            z[i] += 1 << (4-i-(forbidden >> i).bit_count())
    return z


def reconstruct(path):
    data = Path(path).read_bytes()
    assert sha256(data).hexdigest() == "b3ec545fdf03ed5d97e111efb403fd4e4e6a586d0dc30931fc5ce0bf85d3a200"
    supplied = {}
    for line in data.splitlines():
        i, h, mask, first, *vals = map(int, line.split())
        assert len(vals) == 10 and (i, h, mask) not in supplied
        supplied[i, h, mask] = (first, vals[:5], vals[5:])
    past = defaultdict(set)
    for word in product(range(5), repeat=5):
        old = history(word)
        if old and word[-1]:
            past[word[-1]].add(old.removed)
    sphere = [p for p in product(range(-2, 3), repeat=3)
              if norm(p) == 2 and any(distance(p, a) == 1 for a in arms)]
    assert len(sphere) == 17
    catalog = defaultdict(list)
    total = 0
    for h in range(5):
        active = set(arms)-{arms[h]}
        points = {p for p in sphere if any(distance(p, a) == 1 for a in active)}
        meet = {p: [a for a in active if distance(p, a) == 1] for p in points}
        relevant = {i: {r & points for r in past[i] if r.isdisjoint(active)}
                    for i in range(1, 5)}
        for n in (6, 7, 8):
            for shell in combinations(sorted(points), n):
                if sum(len(meet[p]) for p in shell) != 9:
                    continue
                for i in range(1, 5):
                    if not any(x.isdisjoint(shell) for x in relevant[i]):
                        continue
                    ordered = [a for a in order(axes, i) if a in active]
                    masks = [0]*5
                    hits = 0
                    for a in active:
                        j = arms.index(a)
                        idx = {add(a, v): k for k, v in enumerate(symbols(advance(axes, i, j)))}
                        use = [p for p in shell if distance(p, a) == 1]
                        masks[j] = sum(1 << idx[p] for p in use)
                        if not j or len(use) > 3:
                            continue
                        if len(use) == 3 and any((j, idx[p]) in ((1, 0), (3, 3)) for p in use):
                            continue
                        hits += sum(len(meet[p]) == 2 for p in use)
                    if not hits:
                        continue
                    total += hits
                    mask = sum(1 << sphere.index(p) for p in shell)
                    first, encoded, upper = supplied.pop((i, h, mask))
                    assert encoded == masks and not upper[h]
                    sub = tuple(sorted(sum(1 << ordered.index(a) for a in meet[p]) for p in shell))
                    z = partition(sub)
                    assert exponential(first)[1] < Fraction(z[0], z[4]) < exponential(first+1)[0]
                    for j, a in enumerate(ordered):
                        k = upper[arms.index(a)]
                        ratio = Fraction(z[j+1], z[j]-z[j+1])
                        if not k:
                            assert ratio == 1
                        else:
                            assert exponential(k-1)[1] < ratio < exponential(k)[0]
                    catalog[i, h].append(masks)
    assert not supplied and total == 76399
    assert sum(map(len, catalog.values())) == 28465
    print("28465 exact source indices and exit masks, 113860 arm limits, 76399 routes PASS")
    return catalog


def incidences(path, catalog):
    data = Path(path).read_bytes()
    assert sha256(data).hexdigest() == "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6"
    lines = data.splitlines()
    graph = [list(map(int, row.split())) for row in lines[1:]]
    assert len(graph) == int(lines[0]) == 359225
    allowed = []
    for i, d, *children in graph:
        masks = {graph[c][0]: c for c in children}
        assert len(masks) == len(children) == d
        allowed.append(sum(1 << j for j in masks))

    # A bit per catalog entry, indexed by the visible symbols on a given arm.
    tables = {}
    for key, rows in catalog.items():
        constraints = []
        for j in range(5):
            exact = [0]*32
            for b, masks in enumerate(rows):
                exact[masks[j]] |= 1 << b
            for k in range(5):
                for m in range(32):
                    if (m >> k) & 1:
                        exact[m] |= exact[m ^ (1 << k)]
            constraints.append(exact)
        tables[key] = constraints
    total = candidates = 0
    for i, d, *children in graph:
        if not i or d < 4:
            continue
        candidates += 1
        for four in combinations(children, 4):
            hole = 10-sum(graph[w][0] for w in four)
            lookup = tables[i, hole]
            hits = -1
            for w in four:
                hits &= lookup[graph[w][0]][allowed[w]]
            total += hits.bit_count()
    assert (candidates, total) == (166913, 241181776)
    print(candidates, "candidate rows,", total, "compatible comparisons PASS")


if __name__ == "__main__":
    if len(argv) != 3:
        raise SystemExit("usage: python3 -IB forward.py walk.txt nine.txt")
    incidences(argv[1], reconstruct(argv[2]))
