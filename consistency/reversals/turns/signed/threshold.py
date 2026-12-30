"""Witnesses with three to five visible sites and zero response at a named arm."""
from fractions import Fraction as F
from itertools import product
from check import O, X, Y, Z, FRAME, STEPS, neighbors, add, times, sub, walk, advance, dirs, subsets

if not __debug__:
    raise ArithmeticError("enable assertions")

i, m, k, last = sub(O, Y), X, sub(O, Z), Y
arms = (i, m, k, last)
x, y = add(i, k), add(m, k)
r0, s0 = times(2, X), add(x, i)
bridge = add(X, x)
extra = (add(X, Y), add(Y, k))


def patterns(t):
    core = frozenset({O, *arms, x, y, r0, s0, bridge, *extra[:t]})
    assert core & neighbors(O) == set(arms)
    assert core & neighbors(i) == {O, x}
    visible = [(core & neighbors(u)) - {O} for u in arms]
    assert len(frozenset.union(*visible)) == 3+t
    assert sum(map(len, visible)) == 5+2*t
    assert core & neighbors(r0) == {m} and core & neighbors(s0) == {x}
    assert core & neighbors(bridge) == {x, y}

    spine = {add(x, times(j, i)) for j in range(19)}
    ray = {times(1+j, X) for j in range(1, 19)}
    points = core | spine | ray
    # Tests at depth 18. The two rays point away from the finite core.
    prior = [sub(sub(O, X), times(j, Y)) for j in range(19)]
    inputs = [(Y, a, b) for a, b in product(STEPS, repeat=2)]
    start, = [f for f in inputs if advance(f, 0, 2) == FRAME]
    assert walk(points | set(prior), prior[-1], start, [0]*19+[2]) == (points, O, FRAME)
    for step in (2, 4):
        f = advance(FRAME, 2, step)
        offset = sub(x, i if step == 2 else k)
        exit_index = dirs(f).index(offset)
        h, at, _ = walk(points, O, FRAME, [2, step, exit_index])
        assert at == x and spine <= h

    h = core-{O}
    table = []
    for j in range(5):
        a = [0]*4
        for chosen in subsets(h):
            if all(not (neighbors(u) & chosen) for u in chosen):
                a[int(r0 in chosen) + 2*int(s0 in chosen)] += 1
        table.append(tuple(a))
        if j != 4:
            h = h-{arms[j]}
    return table


def verify(t, K, L, M, lower):
    table = patterns(t)
    a0, b0, c0, d0 = table[0]
    a, b, c, d = table[1]
    # Each tuple counts 1, r, s, r*s in this order.
    assert all(j == k and u == v for j, k, u, v in table[2:])
    assert (a0-b0, c0-d0) == (L, M)
    assert (b*a0-a*b0, b*c0+d*a0-a*d0-c*b0, d*c0-c*d0) == (K, K, 0)
    # Increasing in r and decreasing in s throughout [1/2,1]^2.
    assert a > b and c > d and L > M > 0
    assert L*c > (L-M)*a and L*d > (L-M)*b
    minimum = F(6*K, (L+M)*(2*a+b+2*c+d))
    assert minimum > lower
    print(3+t, "sites,", 5+2*t, "paths, minimum share on odds box", minimum)
    print("First two prefix counts", table[0], table[1])


if __name__ == "__main__":
    verify(0, 12, 18, 16, F(1, 52))
    verify(1, 18, 18, 16, F(1, 46))
    verify(2, 37, 23, 20, F(1, 40))
