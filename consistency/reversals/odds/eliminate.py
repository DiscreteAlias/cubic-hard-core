"""Independent graph counts at both endpoints of the common ray."""
from fractions import Fraction
from itertools import product

if not __debug__:
    raise RuntimeError("assertions required")


def touch(v):
    for i, j in product(range(3), (-1, 1)):
        w = list(v)
        w[i] += j
        yield tuple(w)


def around(sites):
    return {p for v in sites for p in touch(v)}


def norm(p):
    return sum(map(abs, p))


def regions():
    origin, back = (0,0,0), (-1,0,0)
    first = set(touch(origin)) - {back}
    second = around(first) - {origin}
    # The child center is -Y. Remove earlier siblings X and -Z.
    exits = set(touch((0,-1,0))) - {origin}
    u = {v for v in around(exits) if norm(v) == 3}
    whole = {v for v in around(second) if norm(v) == 3}
    h = sorted(t for t in around(u) if norm(t) == 4)
    t = {p for j, p in enumerate(h) if 32967745 & (1 << j)}
    core = (first | second) - {(0,0,-2), (1,0,0), (0,0,-1)}
    small = core | u | t | {(0,3,0)}
    large = small | whole | {v for v in around(t) if norm(v) == 5}
    assert len(t) == 12 and (len(small), len(large)) == (45, 95)
    return small, large


def count(sites):
    """Sum out a vertex at a time, combining every factor containing it."""
    adj = {v: set(touch(v)) & sites for v in sites}
    factors = []
    while adj:
        x = min(adj, key=lambda v: (len(adj[v]), v))
        active = [(t, w) for t, w in factors if x in t]
        factors = [(t, w) for t, w in factors if x not in t]
        scope = sorted(adj[x])
        assert all(set(t) <= {x, *scope} for t, _ in active)
        # Only original edges impose exclusion. Extra adjacencies produced
        # by the elimination order track the scopes of remaining factors.
        graph = sum(1 << i for i, v in enumerate(scope) if v in touch(x))
        values = [1] * (2 << len(scope))
        for i in range(1 << len(scope)):
            if i & graph:
                values[2*i+1] = 0
        for t, w in active:
            indices = [0]
            for v in [x]+scope:
                mask = 1 << t.index(v) if v in t else 0
                indices.extend([k+mask for k in indices])
            values = [v*w[j] for v, j in zip(values, indices, strict=True)]
        factors.append((scope, [a+b for a, b in zip(values[::2], values[1::2])]))
        for v in scope:
            adj[v].remove(x)
            adj[v] |= adj[x] - {v}
        del adj[x]
    total = 1
    for t, w in factors:
        assert not t
        total *= w[0]
    return total


def check(sites):
    def z(on=(), off=()):
        assert set(on) | set(off) <= sites
        assert not (set(on) & (set(off) | around(on)))
        return count(sites - set(off) - set(on) - around(on))

    center = (0,-1,0)
    order = [(-1,-1,0), (0,-2,0), (0,-1,1), (0,-1,-1), (1,-1,0)]
    assert set(order) == set(touch(center)) & sites
    x, u, y = (-3,-1,0), (-2,-1,0), (3,-1,0)
    den = z()
    num = -200206*den + 994072*z([order[-1]]) - 483356*z([order[3]])
    e = [z([], [center]+order[:j]) for j in range(6)]
    assert e[0]+e[5] == den
    print("vertices", len(sites), "Z", den, "N", num, "E", e)
    return den, num, e, z([x, y]), z([y], [x, u])


small, large = regions()
for removed in [set(), {(0,3,0)}]:
    z1, n1, e1, a1, b1 = check(small-removed)
    z2, n2, e2, a2, b2 = check(large-removed)
    s = 230*z2 - n2
    t = n1 - 230*z1
    assert s > 0 and t > 0
    rho = Fraction(s*a1+t*a2, s*b1+t*b2)
    e = [s*x+t*y for x, y in zip(e1, e2)]
    score = Fraction(e[5], e[0]+e[5])*sum(1-Fraction(y, x) for x, y in zip(e, e[1:]))
    print("odds", rho, "coefficient", float(score))
    assert Fraction(9755, 10000) < rho < Fraction(9757, 10000)
    assert Fraction(24585, 100000) < score < Fraction(24586, 100000)
    if not removed:
        assert rho == Fraction(25357934094200176440709861423507,
                               25992026669837111719989240548857)
