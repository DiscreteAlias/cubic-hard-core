"""Signed occupation bounds and first completions in two induced tubes."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import isqrt, prod

if not __debug__:
    raise RuntimeError("enable assertions")

GAMMA = Q(11153, 10000)
R = 20
FRAME = (1, 2, 3)
ORIGIN = (0, 0, 0)
# Entries are signed frame axes. Symbols index the allowable axes below.
ORDER = ((1, -3, -2, 3, 2), (1, -2, -3, 3, 2), (-2, 1, -3, 3, 2),
         (1, 3, -2, -3, 2), (1, 3, -3, -2, 2))
SYMBOL = (1, 2, -2, 3, -3)


def children(state):
    graph, v, frame, last = state
    assert v in graph
    h = graph - {v}
    for d in ORDER[last]:
        symbol = SYMBOL.index(d)
        a = frame[abs(d)-1] * (1 if d > 0 else -1)
        w = tuple(x + (a == j) - (a == -j) for j, x in enumerate(v, 1))
        if w not in h:
            continue
        axes = frame
        if symbol:
            rev = -1 if (32262998 >> (5*last+symbol)) & 1 else 1
            axes = a, frame[0], rev * frame[4-abs(d)]
        yield symbol, (h, w, axes, symbol)
        h = h - {w}


def child(s, i):
    return dict(children(s))[i]


def paths(s):
    arms = {i: dict(children(c)) for i, c in children(s)}
    counts = Counter(u[1] for exits in arms.values() for u in exits.values())
    return arms, counts


def marks(s):
    arms, counts = paths(s)
    if not s[-1] or len(arms) != 4 or counts.total() < 9 or len(counts) < 6:
        return set()
    result = set()
    for i, exits in arms.items():
        if not i or len(exits) > 3:
            continue
        if len(exits) == 3 and {1: 0, 3: 3}.get(i) in exits:
            continue
        result.update((i, j) for j, u in exits.items() if counts[u[1]] == 2)
    return result


# Enumerate independent subsets of the entire 3 by 3 layer in physical coordinates.
SITES = tuple(product(range(-1, 2), repeat=2))
BIT = {v: 1 << i for i, v in enumerate(SITES)}
EDGES = [BIT[v] | BIT[w] for v in SITES for w in SITES
         if v < w and sum(abs(a-b) for a, b in zip(v, w)) == 1]
MASKS = [m for m in range(512) if not any(m & e == e for e in EDGES)]
assert len(MASKS) == 63 and MASKS[0] == 0


@cache
def predecessors(layer):
    return [[j for j, a in enumerate(MASKS) if not (a & b) and (a & layer) == a]
            for b in MASKS]


@cache
def counts(layers):
    # Entry b is the count compatible with subset b in an extra next layer.
    if not layers:
        return (1,) * len(MASKS)
    c = counts(layers[:-1])
    return tuple(sum(c[j] for j in indices) for indices in predecessors(layers[-1]))


def partition(graph):
    layers = [0]*(2*R+1)
    for x, y, z in graph:
        assert -R <= x <= R
        layers[x+R] |= BIT[y, z]
    return counts(tuple(layers))[0]


@cache
def occupation(state):
    g, v = state[:2]
    assert v in g and abs(v[0]) < R

    def extremum(parity):
        h = {w for w in g if abs(w[0]) < R or sum(w) % 2 != parity}
        return 1 - Q(partition(h - {v}), partition(h))

    lo, hi = extremum(sum(v) % 2), extremum(1 - sum(v) % 2)
    assert Q(1, 33) <= lo <= hi <= Q(1, 2)
    return lo, hi


def root(x, up):
    unit = 10**12
    a = isqrt(x.numerator * unit**2 // x.denominator)
    return Q(a + up, unit)


def bounds(s, pending=frozenset()):
    marked = marks(s)
    arms = dict(children(s))
    assert pending <= arms.keys()
    # One pin mask gives opposite extremal directions at parent and child.
    # Their ordered odds must still give the true parent marginal.
    for side in (0, 1):
        odds = prod(1 - occupation(c)[1-side] for c in arms.values())
        assert occupation(s)[side] == odds/(1+odds)

    def evaluate(up):
        numerator, denominator = 0, 0
        for i, c in arms.items():
            z = sum((GAMMA if (i, j) in marked else 1) * occupation(d)[up]
                    for j, d in children(c)) or Q(1, 16)
            factor = GAMMA if i in pending else 1
            numerator += occupation(c)[up] * root(factor*z, up)
            denominator += occupation(c)[1-up] * factor
        return numerator**2 / denominator

    return evaluate(0), evaluate(1)


def window(square):
    graph = frozenset((x, y, z) for x in range(-R, R+1) for y, z in SITES
                      if (square or not y*z) and (x >= 0 or y or z))
    return graph, ORIGIN, FRAME, 0


def report(label, s, pending=frozenset()):
    lo, hi = bounds(s, pending)
    p = occupation(s)[1]
    print(label, "C in billionths", int(lo*10**9), int(hi*10**9)+1,
          "upper p in billionths", int(p*10**9)+1)
    return lo, hi, p


def square():
    center = window(True)
    assert len(dict(children(center))) == 5 and not marks(center)
    turn = child(center, 4)
    assert turn[1] == (0, 0, -1)
    assert turn[-2] == (-3, 1, -2)
    arms, count = paths(turn)
    assert len(arms) == 4 and count.total() == 12 and len(count) == 8
    marked = marks(turn)
    assert marked == {(2, 3), (2, 4), (4, 3), (4, 4)}
    arm = child(turn, 4)
    assert arm[1] == (0, 1, -1) and not marks(arm)
    end = child(arm, 4)
    assert end[1] == (1, 1, -1)
    assert child(child(end, 0), 0)[1] == (3, 1, -1)
    print("Square turn", turn[1], "marks", sorted(marked), "endpoint", end[1])
    a, _, p = report("Square center", center)
    b, _, _ = report("Square turn", turn)
    c, _, _ = report("Square arm", arm, {k for j, k in marked if j == 4})
    assert a > Q(11675, 10000) and p < Q(243, 1000)
    assert b > Q(935, 1000) and c > Q(683, 1000)
    assert Q(11675, 10000)**20 * Q(935, 1000) * Q(683, 1000) > Q(14137, 1000)
    assert Q(243, 1000)**20 / 4 < Q(13, 10**14)
    print("22 edges, G above 14.137, path mass below 13/10^14")


def cross():
    a, b, p = report("Cross center", window(False))
    assert a > Q(1074587, 10**6) and b < Q(1074589, 10**6)
    assert p < Q(188, 1000)
    # Reconstruct the end of the cross tube with its last six complete layers.
    g = {(x, y, z) for x in range(-10, -4) for y, z in SITES
         if not y*z and (x == -5 or y or z)}
    g |= {(x, 0, 0) for x in range(-4, 1)}
    g |= {(-1, 1, -1), (0, 1, -2), (0, 1, -1), (0, 1, 0), (0, 2, 0),
          (1, -1, -1), (1, 0, -2), (1, 0, -1), (1, 1, -2), (1, 1, -1),
          (1, 2, -1), (1, 2, 0), (2, 0, -1), (2, 1, -1), (2, 1, 0)}
    s = frozenset(g), (-5, 0, 0), FRAME, 0
    for i in map(int, "0000010143"):
        assert not marks(s)
        s = child(s, i)
    assert marks(s) == {(1, 1), (1, 3), (3, 4), (4, 1)}
    end = child(child(s, 3), 4)
    assert end[1] == (0, 1, -2)
    child(child(end, 2), 3)
    print("Cross turn", s[1], "marks", sorted(marks(s)), "endpoint", end[1])


if __name__ == "__main__":
    square()
    cross()
