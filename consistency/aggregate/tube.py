"""Exact occupancy enclosures and an all-orders aggregate certificate in a 3 by 3 tube."""
from itertools import product
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Checks require assertions")
V = list(product(range(-1, 2), repeat=2))
mid = 1 << V.index((0, 0))


def edge(u, v):
    return sum(abs(x-y) for x, y in zip(u, v)) == 1


ind = [a for a in range(1 << len(V)) if all(
    not (a >> i & 1 and a >> j & 1)
    for i, u in enumerate(V) for j, v in enumerate(V) if edge(u, v))]
assert len(ind) == 63


def step(values, gone):
    return [0 if a & gone else sum(v for b, v in zip(ind, values) if not a & b) for a in ind]


def bound(parity, radius=3):
    left = right = [int(a == 0) for a in ind]
    for k in range(radius, 0, -1):
        # The external configuration may delete vertices on the two end faces.
        end = sum(1 << i for i, (y, z) in enumerate(V)
                  if k == radius and (k+y+z) % 2 == parity)
        # Earlier neighbors of the previous centers in the chosen orders.
        side = sum(1 << i for i, (y, z) in enumerate(V)
                   if abs(y)+abs(z) == 1 and (k+y+z) % 2 == parity)
        left = step(left, end | mid | side)
        right = step(right, end)
    w = [a*b for a, b in zip(step(left, 0), step(right, 0))]
    return F(sum(x for x, mask in zip(w, ind) if mask & mid), sum(w))


lo, hi = bound(0), bound(1)
assert F(12, 100) < lo == F(482156944, 3930350841)
assert F(36, 100) > hi == F(324061, 993385)
print("central path p in", lo, hi)
missing = [0]*4
for x, y, z in product(range(-3, 4), repeat=3):
    d = abs(x)+abs(y)+abs(z)
    if d <= 3 and (max(abs(y), abs(z)) >= 2 or (x, y, z) == (-1, 0, 0)):
        missing[d] += 1
assert sum(missing) >= 8 and missing[3] >= 3
print("guaranteed missing by shell", missing[1:])

cost = [F(a, 10**7) for a in (0, 1715730, 2117852, 2299808, 2403682, 2470880)]
for d in range(1, 6):
    c = cost[d]
    assert cost[d-1] < c and (d-c)**(d+1) <= c*(d+1)**(d+1)

# The two copies of u represent the two axial neighbors.
nbr = {u: [u, u] + [v for v in V if edge(u, v)] for u in V}
W = {(4, 4): 514619, (4, 5): 754031, (5, 4): 453707, (5, 5): 690945,
     (5, 6): 1000000, (6, 5): 608763, (6, 6): 916013}


def weight(a, b):
    return W[len(nbr[a]), len(nbr[b])]


ratios = []
for u in V:
    for v in nbr[u]:
        rest = nbr[v].copy()
        rest.remove(u)
        for mask in range(1 << len(rest)):
            w = sum(weight(v, x) for i, x in enumerate(rest) if mask >> i & 1)
            ratios.append(cost[mask.bit_count()] * w / weight(u, v))
assert max(ratios) < F(951, 1000)**2
print("checked", len(ratios), "rows, maximum squared bound", max(ratios))
