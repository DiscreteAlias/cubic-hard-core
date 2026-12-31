"""First nonfull exit after a run, keeping the entry mask and the common shell."""
from itertools import combinations, product
from functools import cache
from math import prod, sqrt
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise ArithmeticError("enable assertions")

helpers = run_path(str(Path(__file__).with_name("runs.py")))
D, X, Y, Z, origin = (helpers[k] for k in ("D", "X", "Y", "Z", "origin"))
orders, directions, add, neg = (helpers[k] for k in ("orders", "directions", "add", "neg"))
trial, proposal, down, scale = (helpers[k] for k in ("trial", "proposal", "down", "S"))
full = tuple(range(5))
keys = list(product(full, full))
entries = [s for n in range(1, 5) for s in combinations(full, n)]


@cache
def profile(i, j, present):
    # From a parent with symbol i, go to a full source along j.
    later = set(orders[i][orders[i].index(j)+1:]) & set(present)
    deleted = {origin, neg(X)} | {D[k] for k in full if k != j and k not in later}
    axes = D
    if j:
        last = Z if j <= 2 else Y
        if (32262998 >> (5*i+j)) & 1:
            last = neg(last)
        axes = directions(D[j], X, last)
    arms = [add(D[j], v) for v in axes]
    assert not deleted.intersection(arms)
    masks = [{add(u, x) for x in (*D, neg(X))}-deleted-{D[j]} for u in arms]
    active = {k for k, m in enumerate(masks) if len(m) == 5}
    shell = set.union(*masks)
    counts = []
    for start in range(6):
        z = 0
        for bits in product((0, 1), repeat=5-start):
            free = shell.copy()
            for bit, k in zip(bits, orders[j][start:]):
                if bit:
                    free -= masks[k]
            z += 1 << len(free)
        counts.append(z)
    lower = [0]*5
    for m, k in enumerate(orders[j]):
        lower[k] = 1-F(counts[m+1], counts[m])
    assert all(F(1, 33) <= a <= F(1, 2) for a in lower)
    return active, lower


def verify(a, lower, bound=None, price=False):
    # The proposal maximizes a.x/M(x). Only the final tangent is trusted.
    value, y = trial(a, lower)
    if bound is None:
        bound = F(int(value*10**9)+3, 10**9)
    _, y = trial(a, lower, bound)
    y = [F(round(v*scale), scale) for v in y]
    assert all(0 <= v < 1 for v in y)
    m2 = 1+1/prod(1-v*v for v in y)
    up = down(m2)+F(1, scale)
    high = down(F(1, 2))+F(1, scale)
    gap = bound*m2
    for b, l, v in zip(a, lower, y):
        slope = bound*(m2-1)*v/(1-v*v)
        gap += min(slope*(x-v)-up*b*x for x in (down(l), high))
        if not b and price:
            assert v > F(24, 100)
    assert gap > 0
    return bound


def arms(previous, reward, i, j, present):
    active, lower = profile(i, j, present)
    return [max(reward, previous[j, k] if k in active else 0) for k in full], lower


@cache
def tail(t):
    v = dict.fromkeys(keys, 1.5)
    for _ in range(85):
        v = {(i,j): float(t)*trial(*arms(v, 1, i, j, full))[0] for i,j in keys}
    w = proposal(None)
    v = {k: F(round(x*10**10), 10**10)+w[k+(True,)]/10**6 for k,x in v.items()}
    for i, j in keys:
        verify(*arms(v, 1, i, j, full), bound=v[i,j]/t)
    return v


def sweep(t, short, long, bound):
    # At seven or more full vertices the terminal reward is zero or one.
    v = tail(t) if long else dict.fromkeys(keys, 0)
    for length in range(6, 1, -1):
        v = {(i,j): t*verify(*arms(v, short, i, j, full)) for i,j in keys}
    maximum = F(0)
    for i, present in product(full, entries):
        # At the first full vertex an immediate exit is disallowed.
        a = [t*verify(*arms(v, 0, i, j, present), price=True) for j in present]
        # The initial vertex is nonfull. Every child is allowed to start a run.
        maximum = max(maximum, t*verify(a, [F(0)]*len(a)))
    assert maximum < bound
    print("edge", t, "short", short, "long", long, "cap", bound,
          "rounded up in billionths", int(maximum*10**9)+1)


for i, j in keys:
    assert profile(i, j, full) == helpers["geometry"](i, j)
print(len(keys), "full-parent cases and", len(entries)*5, "entry masks")
sweep(F(1), F(1), False, F(86134, 100000))
sweep(F(1), F(1), True, F(92219, 100000))
sweep(F(1), F(11, 10), True, F(9921, 10000))
sweep(F(253, 250), F(1), True, F(994, 1000))
