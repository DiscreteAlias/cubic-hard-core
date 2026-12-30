"""Exact finite counts for two paths into the same exterior component."""
from fractions import Fraction as F
from functools import cache
from math import prod

from verify import (A, D, O, X, Y, Z, FRAME, add, advance, bits, deleted,
                    directions, history, mul, neighbors, norm, points,
                    read_coefficients, sub, subsets, z)

if not __debug__:
    raise RuntimeError("Run without -O so that all tests execute.")


def sign(v):
    return (-1) ** norm(v)


@cache
def count(g):
    """Independent-set count and sum of the staggered occupation total."""
    if not g:
        return 1, 0
    v = min(g, key=lambda p: (p[1], p[0], p[2]))
    rest = g - {v}
    a, sa = count(rest)
    b, sb = count(rest - neighbors(v))
    return a+b, sa+sb+sign(v)*b


def message(g, v):
    """Probability and signed log-odds derivative centered at v."""
    assert v in g
    a, sa = count(g - {v})
    b, sb = count(g - {v} - neighbors(v))
    return F(b, a+b), 1 + sign(v)*(F(sb, b) - F(sa, a))


def connected(g, v):
    result, todo = set(), {v}
    while todo:
        w = todo.pop()
        result.add(w)
        todo.update((neighbors(w) & g) - result)
    return frozenset(result)


def route(g, symbols):
    frame, l, v = FRAME, 3, O
    sites, messages = [v], [message(g, v)]
    for j in symbols:
        assert sub(v, frame[0]) not in g
        target = add(v, directions(frame)[j])
        g -= deleted(v, frame, l, j)
        assert target in g
        g = connected(g, target)
        v, frame, l = target, advance(frame, l, j), j
        sites.append(v)
        messages.append(message(g, v))
    return sites, messages, g


def potential(g, coeff):
    exits = neighbors(O) & g
    assert exits == set(D) - {Y}
    rest = g - exits - {O}
    # Occupied center, followed by all occupied exit masks at vacant center.
    total = coeff[0] * count(rest)[0]
    for s in subsets(29):
        available = rest
        for i in range(5):
            if s >> i & 1:
                available -= neighbors(D[i])
        total += coeff[s] * count(available)[0]
    return F(total, count(g)[0])


def example(n, coeff):
    core = {O, X, D[2], Z, D[4]} | points(A)
    exterior = {mul(-k, Y) for k in range(2, n+1)}
    for k in range(2, n+1, 2):
        lateral = {X, mul(-1, X), Z, mul(-1, Z)}
        if k == 2:
            lateral.remove(Z)
        exterior.update(add(mul(-k, Y), e) for e in lateral)
    g = frozenset(core | exterior)
    assert not history((0, 0, 0, 4, 3), True) & g
    assert bits(g) == A | bits({z})
    assert {(a, b) for a in core for b in neighbors(a) & exterior} == {(D[2], z)}

    path2, m2, g2 = route(g, (2, 0))
    path3, m3, g3 = route(g, (3, 3, 2, 1))
    assert path2 == [O, D[2], z]
    assert path3 == [O, Z, sub(Z, Y), D[2], z]
    assert g2 == g3 == exterior
    (p, c), (p2, c2), (pz, cz) = m2
    (_, _), (p3, c3), (pb, cb), (py, cy), (_, _) = m3
    for j in (0, 4):
        assert route(g, (j,))[1][-1] == (F(1, 2), 1)
    s = pz / (1-pz)
    v = potential(g, coeff)
    assert v == -(22110786+15549565*s)/(120+84*s) > -184294
    assert p == 4*(1+s)/(30+21*s)
    assert p2 == 1/(3+2*s) and p3 == (2+s)/(26+17*s)
    assert pb == (1+s)/(3+2*s) and py == 1/(2+s)
    assert c2 == F(3, 2) + pz*cz
    assert cy == 1 + pz*cz and cb == 1 + py*cy
    assert c3 == F(5, 2) + pb*cb
    assert c == 2 + p2*c2 + p3*c3

    w2, w3 = [prod(q for q, _ in route_data[:-1]) for route_data in (m2, m3)]
    f2, f3 = [prod(q * child / parent
                   for (_, parent), (q, child) in zip(data, data[1:]))
              for data in (m2, m3)]
    assert w2+w3 == 9*p/(26+17*s) <= F(3, 65)
    assert (f2+f3)*c == 9*pz*cz/(26+17*s)
    assert f2/(f2+f3) == (26+17*s)/(27+18*s)
    if n == 3:
        assert s == F(1, 16) and cz == 3
        print("Example at length 3, V", v, "C", c, "C_z", cz)
        print("Path weights", w2, w3)
        print("Finite path flows", f2, f3, "conditional share", f2/(f2+f3))


if __name__ == "__main__":
    coeff = read_coefficients()[3, 4]
    for n in (3, 5, 9, 17, 33):
        example(n, coeff)
    upper = F(4494, 68869)
    assert (26+17*upper)/(27+18*upper) == F(1866992, 1940355) > F(481, 500) > F(43, 45)
    assert 9*upper/((1+upper)*(26+17*upper)) < F(1, 49)
    print("Both routes agree at the terminal component for lengths 3, 5, 9, 17, 33")
