#!/usr/bin/env python3
"""Independent exact check of the turn (0,2), including a two-pair test."""
from fractions import Fraction as F
from itertools import combinations
from math import prod

if not __debug__:
    raise SystemExit("Run without -O so all comparisons execute.")


def add(a, b):
    return tuple(i + j for i, j in zip(a, b))


def distance(a, b):
    return sum(abs(i - j) for i, j in zip(a, b))


O = (0, 0, 0)
D = tuple(tuple(sign * (axis == j) for j in range(3))
          for axis in range(3) for sign in (1, -1))
X, mX, Y, mY, Z, mZ = D


def neighbors(v):
    return {add(v, d) for d in D}


# Move from the old origin along symbol 2 (-Y). The only inputs from
# the order rule are the direction lists, the symbol map and the flip word.
symbols = (0, 2, 3, 4, 5)
old_order = (0, 5, 3, 4, 2)
new_order = (3, 0, 5, 4, 2)
step = D[symbols[2]]
frame = (step, X, mZ if (32262998 >> 2) & 1 else Z)


def recenter(v):
    return tuple(sum((i - j) * e for i, j, e in zip(v, step, axis))
                 for axis in frame)


removed = {O, mX} | {D[i] for i in old_order[:old_order.index(symbols[2])]}
holes = set(map(recenter, removed))
assert holes == {mX, add(mX, Y), add(mX, mY), add(mX, Z)}
children = neighbors(O) - holes
shell = set.union(*(neighbors(v) for v in children)) - holes - {O}
order = [D[i] for i in new_order]
assert set(order) == children and [symbols.index(i) for i in new_order] == [2, 0, 4, 3, 1]
assert len(shell) == 14 and add(mX, mX) not in shell
S = shell - {(-1, 0, -1), (0, -1, 1), (0, 0, 2), (1, -1, 0)}
assert len(S) == 10
vertices = [O] + order + sorted(shell)
assert all(distance(v, O) == 2 and len(neighbors(v) - set(vertices)) >= 4 for v in S)
bit = {v: 1 << j for j, v in enumerate(vertices)}


def mask(points):
    return sum(bit[v] for v in points)


# Extend each independent subset of each prefix in all legal ways.
states = [0]
for v in vertices:
    forbid = mask(neighbors(v).intersection(vertices))
    states += [m | bit[v] for m in states if not m & forbid]
assert len(states) == 37681
scale = 16 ** len(S)
weights = [scale + 369 * 16 ** (len(S) - k) for k in range(len(S) + 1)]
assert all(a*c > b*b for a, b, c in zip(weights, weights[1:], weights[2:]))
marked = mask(S)
law = {m: weights[(m & marked).bit_count()] for m in states}
for m, w in law.items():
    # Every legal flip has a unique occupied endpoint.
    for v, b in bit.items():
        if m & b:
            vacant = law[m ^ b]
            if v in S:
                assert w < vacant < 16*w
            else:
                assert w == vacant


def mass(occupied=(), vacant=()):
    on, off = mask(occupied), mask(vacant)
    assert not on & off
    return sum(w for m, w in law.items() if (m & (on | off)) == on)


total = mass()
assert total == 123085851094297120
p = F(mass([O]), total)
pi = [F(mass([v], [O] + order[:i]), mass([], [O] + order[:i]))
      for i, v in enumerate(order)]
assert p / (1 - p) == prod(1 - t for t in pi)
# Row (2,5) of drift.txt has only masks 0, 2 and 8 nonzero.
V = -200206 + F(994072*mass([Y]) - 483356*mass([Z]), total)
coefficient = p * sum(pi)
cap = F(247088, 10**6)
argmax = (1 + cap) / 6
assert (5*argmax - cap) * (1 - argmax)**5 < cap
assert 229 < V < 230
assert 245697 < 10**6 * coefficient < 245698
assert F(994, 1000) * cap < coefficient < cap
print("independent sets, scaled mass", len(states), total)
print("p", p)
print("ordered child probabilities", *pi)
print("V", V)
print("p sum p_i", coefficient)


def odds(v, pins=(), vacant=()):
    return F(mass([v, *pins], vacant), mass(pins, [v, *vacant]))


# Published test. Also try the same pins without observing y.
x, y = (0, -2, 0), mY
a, b = (0, 1, 1), (1, 0, -1)
assert neighbors(x).intersection(vertices) == {y}
far = [v for v in vertices if distance(v, x) == 4]
assert a in far and b in far
r = odds(x, [a, b], [y])
upper = F(32, 33)
assert 98413 < 10**5 * r < 98414 and upper < r < 1
assert odds(x) < F(1, 4) and odds(x, [a, b]) > upper**3
pairs = list(combinations(far, 2))
with_y = sum(upper < odds(x, pins, [y]) < 1 for pins in pairs)
without_y = sum(odds(x, pins) > upper**3 for pins in pairs)
assert (len(pairs), with_y, without_y) == (45, 28, 21)
print("original odds, rejected pairs", r, with_y, "of", len(pairs))
print("without y, unpinned and pinned odds", odds(x), odds(x, [a, b]))
print("without y, rejected pairs", without_y, "of", len(pairs))

# Separation using only two occupied pairs, even after averaging over exteriors.
q, u, s = X, add(Y, Z), add(Z, Z)
assert {q, u, s} <= set(vertices) and distance(q, u) == distance(q, s) == 3
common = neighbors(u) & neighbors(s)
assert common == {Z, add(Y, s)}
factor = 1 + 2**len(neighbors(u) - common)
qu, qs = mass([q, u]), mass([q, s])
assert (factor, qu, qs) == (17, 903389362257920, 9260629928181760)
gap = F(factor*qu - 2*qs, total)
assert gap == -F(19772754362368, 769286569339357) < 0
print("pair masses", qu, qs)
print("17 P(q,u) - 2 P(q,s)", gap)
