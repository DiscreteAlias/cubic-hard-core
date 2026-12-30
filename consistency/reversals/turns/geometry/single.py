"""A whole-shell comparison and an induced failure of the unpenalized row."""
from fractions import Fraction as F
from sharp import count, route, connected
from verify import (O, X, Y, Z, D, FRAME, ORDER, neighbors, history, deleted,
                    advance, invert, sub, add, mul, directions)

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def intervals():
    Q, c = F("0.9994"), F(21, 20)
    u = F("0.096")
    assert F(17, 277) > F("0.060")
    assert 1 + u + u*u/2 > F(11, 10)
    # For a <= R <= b, bound every path sum from above and U(v) from below.
    worst = (0, 0)
    for i in range(16, 256):
        a, b = F(i, 256), F(i+1, 256)
        weight = 3*b/((17+5*a)*(4+a))
        p = (1+a)/(17+5*a)
        lower = F("0.85")*(p+p*p/2)-F("0.024")
        terminal = min(F("2.6"), F("1.6")+F(7, 8)*(1-a*a)/(2*a))
        assert lower > 0
        ratio = weight*terminal/(Q**3*lower)
        worst = max(worst, (ratio, i))
    assert worst[0] < F(9, 10) < 1/c**2
    print("240 exterior intervals, ratio below 9/10, largest bound at bin", worst[1])
    assert F(1, 5) + F(1, 50) == F("0.22")
    u = F("0.29")
    assert 1 + u + u*u/2 + u**3/6 > F(4, 3)
    assert F(3, 7)*F("0.41") > 30*F("0.0056")


def prefix(g):
    """Construct an actual past and run the ordered deletions forward."""
    word = tuple(map(int, "010103404143"))
    gone = history(word, True)
    assert gone.isdisjoint(g) and max(p[1] for p in gone) == 1
    v, frame = O, FRAME
    past = []
    for i, j in reversed(list(zip(word, word[1:]))):
        v = sub(v, frame[0])
        frame = invert(frame, i, j)
        past.append(v)
    assert v == (2, 0, 1) and frame[0] == (-1, 0, 0)
    h = g | frozenset(past) | {(n, 0, 1) for n in range(3, 24)}
    v = (23, 0, 1)
    for i, j in [(0, 0)]*21 + list(zip(word, word[1:])):
        assert v in h and sub(v, frame[0]) not in h
        w = add(v, directions(frame)[j])
        h -= deleted(v, frame, i, j)
        assert w in neighbors(v) and w in h
        h = connected(h, w)
        assert g <= h
        frame = advance(frame, i, j)
        v = w
    assert (v, frame, h) == (O, FRAME, g)


def witness(n):
    x = add(Y, Z)
    ray = frozenset(add(x, mul(j, Y)) for j in range(1, n+1))
    g = ray | {O, X, Y, Z, D[4], x}
    prefix(g)
    assert [D[int(j)] for j in ORDER[3] if D[int(j)] in g] == [X, Z, D[4], Y]
    e, em, ge = route(g, (3, 4))
    l, lm, gl = route(g, (1, 3))
    assert e == [O, Z, x] and l == [O, Y, x]
    assert ge == ray | {x, Y} and gl == ray | {x}
    (p, _), (pi, _), (px, _) = em
    (_, _), (pk, _), (py, _) = lm
    R = py/(1-py)
    assert F(1, 2) <= R <= F(2, 3)
    assert p == (1+R)/(17+5*R)
    assert pi == 2/(4+R) and px == R/(2+R) and pk == 1/(2+R)
    assert p*(pi*px+pk*py) == 3*R/((17+5*R)*(4+R))
    assert F(1, 5) <= px <= F(1, 4) and pi >= F(3, 7)
    if n == 2:
        assert (px, pi) == (F(1, 4), F(3, 7))

    # Response to a change in log activity at the far end of the ray.
    tip = add(x, mul(n, Y))
    def score(h):
        return F(count(h-{tip}-neighbors(tip))[0], count(h)[0])
    h = g - {O}
    change = score(h-neighbors(O))-score(h)
    assert change
    a = {}
    for j in map(int, ORDER[3]):
        if D[j] in h:
            a[j] = (score(h-{D[j]})-score(h))/change
            h = h - {D[j]}
    assert a[0] == a[4] == 0 and sum(a.values()) == 1
    assert a[3] == 2*(1+R)/(3*(2+R)) and a[1] == (4+R)/(3*(2+R))
    return a[3], a[1]


if __name__ == "__main__":
    intervals()
    split = [witness(n) for n in range(2, 34)]
    print("Induced paths and signed splits for 32 lengths PASS")
    print("Length two shares", *split[0])
