"""A physical run of consecutive five-child sources with a prescribed end."""
from fractions import Fraction as F
from functools import cache
from math import isqrt, prod

if not __debug__:
    raise ArithmeticError("run with assertions enabled")

# The four transverse bits occur in chronological order 4,2,3,1.
ORDER = ("04231", "02431", "20431", "03241", "03421")
FULL = 16
R = 20
X, Y, Z = FRAME = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


@cache
def path(n):
    return 1 if n <= 0 else path(n-1)+path(n-2)


@cache
def right(blocked):
    # States 0 through 15 occupy only side sites. State 16 occupies the center.
    v = [int(not blocked & i) for i in range(17)]
    for _ in range(R-1):
        v = [sum(x for i, x in enumerate(v) if not i & j) for j in range(17)]
    return v


def local(left, blocked):
    vacancy = [F(path(n-1), path(n)) for j in range(4)
               for n in [R-((left >> j) & 1)]]
    v = right(blocked)
    # Integrate the four left rays, with the current center already vacant.
    # Only the forward center and its four lateral neighbors remain to sum.
    def mass(bits, first):
        return v[bits]*prod(1+vacancy[k] for k in range(first, 4) if not bits >> k & 1)

    p = [mass(FULL, 0)/sum(mass(bits, 0) for bits in range(17))]
    exits = []
    for j, a in enumerate(vacancy):
        w = [mass(bits, j+1) for bits in range(16)]
        b = F(sum(x for m, x in enumerate(w) if m >> j & 1), sum(w))
        exits += [1-a, b]
        odds = a*(1-b)
        p.append(odds/(1+odds))
    return p+exits


def check_interior():
    values = list(zip(*(local(l, b) for l in range(16) for b in range(32))))
    lo, hi = list(map(min, values)), list(map(max, values))
    # The same bounds apply at the next center with the previous center removed.
    zlo = [sum(lo[:5])]+[lo[i]+lo[i+1] for i in range(5, 13, 2)]
    zhi = [sum(hi[:5])]+[hi[i]+hi[i+1] for i in range(5, 13, 2)]
    def root(x):
        return F(isqrt(int(x*10**24)), 10**12)
    lower = sum(a*root(b) for a, b in zip(lo, zlo))**2/sum(hi[:5])
    upper = sum(a*(root(b)+F(1, 10**12)) for a, b in zip(hi, zhi))**2/sum(lo[:5])
    print("C in billionths", int(10**9*lower), int(10**9*upper)+1)
    assert lower > F(1074587, 10**6)
    assert upper < F(1074589, 10**6)
    x = prod(1-p for p in lo[:5])
    assert x/(1+x) < F(188, 1000)
    print("512 exterior choices, central occupation below 0.188")
    return lo, hi


def neg(x):
    return tuple(-b for b in x)


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def children(s):
    graph, v, (x, y, z), last = s
    h = graph-{v}
    for j in map(int, ORDER[last]):
        axis = (x, y, neg(y), z, neg(z))[j]
        u = plus(v, axis)
        if u not in h:
            continue
        frame = (x, y, z)
        if j:
            third = z if j <= 2 else y
            if (32262998 >> (5*last+j)) & 1:
                third = neg(third)
            frame = (axis, x, third)
        yield j, (h, u, frame, j)
        h = h-{u}


def marked(s):
    arms = dict(children(s))
    if len(arms) != 4 or not s[-1]:
        return set()
    nxt = {j: dict(children(c)) for j, c in arms.items()}
    targets = [b[1] for r in nxt.values() for b in r.values()]
    if len(targets) < 9 or len(set(targets)) < 6:
        return set()
    marks = set()
    for j, row in nxt.items():
        if not j or len(row) > 3:
            continue
        if len(row) == 3 and ((j == 1 and 0 in row) or (j == 3 and 3 in row)):
            continue
        for k, b in row.items():
            if targets.count(b[1]) > 1:
                marks.add((j, k))
    return marks


def check_end():
    # The last full cross is at -5. The straight segment reaches the origin.
    graph = {(-5, y, z) for y, z in ((1, 0), (-1, 0), (0, 1), (0, -1))}
    graph |= {(x, 0, 0) for x in range(-5, 1)}
    graph |= {(0, 1, 0), (0, 2, 0), (1, 2, 0), (1, 2, -1), (1, 1, -1),
              (1, 0, -1), (1, 1, -2), (0, 1, -1), (2, 1, -1), (2, 0, -1),
              (1, -1, -1), (1, 0, -2), (0, 1, -2), (-1, 1, -1), (2, 1, 0)}
    s = (graph, (-5, 0, 0), FRAME, 0)
    word = "0000010143"
    assert len(word)+2 == 12
    for j in map(int, word):
        assert not marked(s)
        s = dict(children(s))[j]
    print("Exit source", s[1], "marks", sorted(marked(s)))
    assert s[1] == (1, 1, -1)
    assert marked(s) == {(1, 1), (1, 3), (3, 4), (4, 1)}
    u = dict(children(dict(children(s))[3]))[4]
    assert u[1] == (0, 1, -2)
    assert 3 in dict(children(dict(children(u))[2]))
    assert 33**2*F(11153, 10000) < 1215
    assert F(10745, 10000)**3200 > 14*1215**32
    for a, b in sorted(marked(s)):
        u = dict(children(dict(children(s))[a]))[b]
        print("completion", a, b, u[1], "continuations",
              [(j, k) for j, c in children(u) for k, _ in children(c)])


if __name__ == "__main__":
    check_end()
    check_interior()
