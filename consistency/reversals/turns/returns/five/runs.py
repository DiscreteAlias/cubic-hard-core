"""Two-symbol tests for strings of five-child vertices. Rational final sweep."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod, sqrt
from functools import cache

if not __debug__:
    raise ArithmeticError("enable assertions")

symbols = range(5)
orders = [tuple(map(int, s)) for s in ("04231", "02431", "20431", "03241", "03421")]
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
origin = (0, 0, 0)


def neg(x):
    return tuple(-v for v in x)


def add(x, y):
    return tuple(v+w for v, w in zip(x, y))


def directions(x, y, z):
    return x, y, neg(y), z, neg(z)


D = directions(X, Y, Z)


@cache
def geometry(i, j):
    gone = {origin, neg(X)} | {D[k] for k in orders[i][:orders[i].index(j)]}
    if j:
        third = Z if j <= 2 else Y
        if (32262998 >> (5*i+j)) & 1:
            third = neg(third)
        axes = directions(D[j], X, third)
    else:
        axes = D
    arms = [add(D[j], v) for v in axes]
    assert not gone.intersection(arms)
    masks = [{add(u, x) for x in (*D, neg(X))} - gone - {D[j]} for u in arms]
    available = {k for k, m in enumerate(masks) if len(m) == 5}
    shell = set.union(*masks)
    # The earlier arms in the order are pinned vacant.
    z = []
    for first in range(6):
        count = 0
        for bits in product((0, 1), repeat=5-first):
            free = shell.copy()
            for bit, k in zip(bits, orders[j][first:]):
                if bit:
                    free -= masks[k]
            count += 2**len(free)
        z.append(count)
    lower = [None]*5
    for m, k in enumerate(orders[j]):
        lower[k] = 1-F(z[m+1], z[m])
        assert F(1, 33) <= lower[k] <= F(1, 2)
    return available, lower


def box(weights, key, tilt):
    i, j, full = key
    active, lower = geometry(i, j)
    if tilt is None:
        return [weights[j, k, True] if k in active else 0 for k in symbols], lower
    a = [max(weights[j, k, False],
             (tilt if full else 1)*weights[j, k, True] if k in active else 0) for k in symbols]
    if full:
        return a, lower
    return sorted(a)[1:], [F(0)]*4


# Only a proposal. The verifier needs no optimality or convergence claim.
def trial(a, lower, target=None):
    a = list(map(float, a))
    l = list(map(sqrt, lower))
    lo, hi = 0, 12
    for _ in range(40):
        z = (lo+hi)/2
        y = [max(v, min(sqrt(0.5), 2*u/(z+sqrt(z*z+4*u*u)))) for u, v in zip(a, l)]
        q = prod(1-x*x for x in y)
        total = sum(b*x for b, x in zip(a, y))
        if z < (total/(1+q) if target is None else float(target)/sqrt(q*(1+q))):
            lo = z
        else:
            hi = z
    return total*sqrt(q/(1+q)), y


def proposal(tilt):
    states = (True,) if tilt is None else (False, True)
    w = {key: 1.0 for key in product(symbols, symbols, states)}
    for _ in range(38):
        a = {key: trial(*box(w, key, tilt))[0] for key in w}
        w = {key: v/a[0, 0, True] for key, v in a.items()}
    return {key: F(round(value*10**10), 10**10) for key, value in w.items()}


S = 10**13


def down(x):
    return F(isqrt(int(x*S*S)), S)


def verify(tilt, rate):
    w = proposal(tilt)
    assert all(F(2, 5) < v < 2 for v in w.values())
    slack = 1
    for key, weight in w.items():
        a, lower = box(w, key, tilt)
        y = [F(round(z*S), S) for z in trial(a, lower, rate*weight)[1]]
        assert all(0 <= z < 1 for z in y)
        high = down(F(1, 2))+F(1, S)
        lo = list(map(down, lower))
        # At a zero coefficient spend the entire displacement from
        # the true lower endpoint as a separate linear cost.
        for j, b in enumerate(a):
            if b == 0:
                assert y[j] > F(17, 100)
        m = down(1+1/prod(1-z*z for z in y))
        u = m+F(1, S)
        e = rate*weight
        remainder = e*m
        for j, b in enumerate(a):
            d = y[j]/(1-y[j]**2)
            terms = []
            for x in (lo[j], high):
                v = m if x >= y[j] else u
                terms.append(b*x-e*(v-1/v)*d*(x-y[j]))
            remainder -= max(terms)
        assert remainder > 0, (key, float(remainder))
        slack = min(slack, remainder)
    print("tilt", tilt, "rows", len(w), "rate", rate,
          "minimum tangent slack in trillionths", int(slack*10**12))


if __name__ == "__main__":
    verify(None, F(817765, 10**6))
    verify(F(3, 2), F(135465, 10**5))
    assert F(135465, 10**5)**1000 < F(3, 2)**749
    print("Consecutive five-child frequency below 0.749 at zero score")
