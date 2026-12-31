"""A pair obstruction that survives a required next completion.

Use python3 -IB continuation.py walk.txt p1.bin with the canonical
walk and the first pair pressure table in native int32 format.
"""
from fractions import Fraction as F
from functools import cache
from itertools import product
from struct import unpack
from sys import argv

if not __debug__:
    raise ArithmeticError("enable assertions")


def region():
    sites = {(x, 0, 0) for x in range(-5, -2)}
    classes = {(-2, 1), (-1, 2), (0, 2), (1, 1), (3, 0)}
    for x, y, z in product(range(-3, 4), repeat=3):
        d = abs(x)+abs(y)+abs(z)
        if d <= 2 or (d == 3 and (x, max(abs(y), abs(z))) in classes):
            sites.add((x, y, z))
    assert len(sites) == 49
    return sorted(sites)


points = region()
adj = [sum(1 << j for j, b in enumerate(points)
           if sum(abs(x-y) for x, y in zip(a, b)) == 1) for a in points]
order = ("04231", "02431", "20431", "03241", "03421")
axis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


@cache
def count(mask):
    if not mask:
        return 1
    j = mask.bit_length()-1
    rest = mask ^ (1 << j)
    return count(rest) + count(rest & ~adj[j])


def occupancy(mask, v):
    assert mask >> v & 1
    return F(count(mask & ~((1 << v) | adj[v])), count(mask))


def neg(a):
    return tuple(-x for x in a)


def children(mask, v, row, frame):
    x, y, z = frame
    i = walk[row][0]
    mask ^= 1 << v
    for j in map(int, order[i]):
        step = (x, y, neg(y), z, neg(z))[j]
        u = points.index(tuple(b+c for b, c in zip(points[v], step)))
        assert mask >> u & 1
        r, = [r for r in walk[row][2:] if walk[r][0] == j]
        last = z if j <= 2 else y
        if (32262998 >> (5*i+j)) & 1:
            last = neg(last)
        yield mask, u, r, (step, x, last) if j else frame
        mask ^= 1 << u


def height(state):
    mask, v, row, _ = state
    p = occupancy(mask, v)
    prices.seek((3*row+2)*64)
    ws = unpack("=16i", prices.read(64))
    def h(x):
        return min(F(w, 1 << 24)+j*x for j, w in enumerate(ws))
    t = sum(p**j/j for j in range(1, 32))
    return h(t), h(t + p**32/(32*(1-p)))


def marked(p):
    return F(115, 1000) < p < F(335, 1000)


def verify():
    mask = (1 << len(points))-1
    for x in range(-5, 0):
        v = points.index((x, 0, 0))
        assert (mask & adj[v]).bit_count() == (1 if x < -2 else 5)
        if x == -1:
            parent = occupancy(mask, v)
        mask ^= 1 << v
    for r, v in zip((0, 5, 6, 7), (5, 6, 7, 8)):
        assert v in walk[r][2:] and walk[r][0] == walk[v][0] == 0
    s = (mask, points.index((0, 0, 0)), 8, axis)
    p = occupancy(*s[:2])
    assert marked(parent) and marked(p)
    arms = list(children(*s))
    assert [a[2] for a in arms] == [8, 27, 15, 21, 9]
    ps = [occupancy(*a[:2]) for a in arms]
    assert all(map(marked, ps))
    ends = [list(children(*a)) for a in arms]
    degrees = [[(m & adj[v]).bit_count() for m, v, _, _ in row] for row in ends]
    assert min(map(min, degrees)) == 1 and max(map(max, degrees)) == 4
    print("parent and source", parent, p)
    print("children", *ps)
    print("degrees after four full occurrences", *degrees)
    hs = height(s)
    ha = [height(a) for a in arms]
    hb = [[height(b) for b in row] for row in ends]
    for k, target in enumerate((1084635497, 1084962115)):
        for side in (0, 1):
            if k == 0:
                total = sum(h[side] for h in ha)
            else:
                total = sum(q*sum(h[side] for h in row) for q, row in zip(ps, hb))
            value = p*total/hs[1-side]
            assert F(target, 10**9) < value < F(target+1, 10**9)
        print("immediate returns", k+1, "ratio in billionths between", target, target+1)
    for eta, target in ((F(1), 108994146), (F(997, 1000), 109516748)):
        cost = sum(max(h[0], q*sum(b[0] for b in row)/eta)
                   for h, q, row in zip(ha, ps, hb))
        bound = p*cost/(eta*hs[1])
        assert F(target, 10**8) < bound < F(target+1, 10**8)
        print("target", eta, "required spread above", target, "in hundred-millionths")


with open(argv[1]) as f:
    assert int(next(f)) == 359225
    walk = [list(map(int, next(f).split())) for _ in range(5683)]
with open(argv[2], "rb") as prices:
    verify()
