"""Shared exterior odds, named competing arm, and a conditional cutoff."""
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from check import O, X, Y, Z, FRAME, STEPS, neighbors, add, times, sub, norm, walk, advance

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def check_order(touch, order, weights, scores):
    # x=1, y=2 in the two-bit spin mask. Zero means a vacant pin.
    R, S, W = weights[1:]
    r, s, w = scores[1:]
    assert W >= R*S and W <= min(R, S) and w >= max(r, s)
    assert (S+W)*R*r >= (1+R)*S*W*(w-s)
    assert R >= F(1, 16)
    if sum(bool(t & 2) for t in touch) == 2:
        assert S >= F(1, 16)

    def data(arms):
        # Enumerate every subset of occupied arms in this conditional graph.
        z = d = 0
        for spin, weight in enumerate(weights):
            for occ in range(1 << len(arms)):
                if any((occ >> j & 1) and (spin & touch[a]) for j, a in enumerate(arms)):
                    continue
                z += weight
                d += weight*scores[spin]
        return z, F(d, z)

    vals = [data(order[j:]) for j in range(5)]
    flow = {arm: vals[j+1][1]-vals[j][1] for j, arm in enumerate(order)}
    assert min(flow.values()) >= 0
    assert sum(flow.values()) == vals[-1][1]-vals[0][1]

    for a in (0, 1):
        b = 1-a
        after = order[order.index(a)+1:]
        t = F(1, 2**sum(touch[u] == 2 for u in after))
        if touch[a] == 3:
            X0 = F(1, 2) if b in after else 1
            A = 1+X0*R+t*S+X0*t*W
            value = (X0*R*r+t*S*s+X0*t*W*w)/(A*(A+1))
        else:
            m = 1+int(b in after and touch[b] == 3)
            c = 1+int(b in after and touch[b] == 1)
            u = (R+t*W)/(m+t*S)
            du = (R*r+t*W*w-u*t*S*s)/(m+t*S)
            value = c*du/((c+u)*(2*c+u))
        assert flow[a] == value
    assert 7*flow[1] >= flow[0]
    return flow


def tables():
    assert F(17, 130)*F(68, 65)**2 > F(1, 7)
    total = 0
    for linked, paired in product((0, 1), repeat=2):
        touch = [1, 3 if linked else 1, 2 if (not linked or paired) else 0,
                 2 if paired and not linked else 0]
        assert sum(bool(t & 2) for t in touch) == 1+paired
        odds = (F(1, 16), F(3, 8), F(1))
        values_y = odds if paired else (F(1, 32), F(3, 64), *odds)
        for R, S in product(odds, values_y):
            for W in sorted({R*S, min(R, S), (R*S+min(R, S))/2}):
                weights = (1, R, S, W)
                for r, s, w in ((1, 1, 1), (1, 1, 2), (0, 1, 1), (1, 0, 1)):
                    for order in permutations(range(4)):
                        check_order(touch, order, weights, (0, r, s, w))
                        total += 1
    print("Exact exterior and response tests over all arm orders", total)


def example(n):
    x, y = add(Y, Z), times(2, Z)
    bridge = add(Y, y)
    star = (X, Z, times(-1, Z), Y)
    a = frozenset(add(x, times(j, Y)) for j in range(n+1))
    b = frozenset(add(y, times(j, Z)) for j in range(n+1))
    g = a | b | {O, *star, bridge}
    assert g & neighbors(O) == set(star)
    assert g & neighbors(Y) == {O, x} and g & neighbors(Z) == {O, x, y}
    assert g & neighbors(bridge) == {x, y}
    assert not any(neighbors(u) & b for u in a)
    assert g & neighbors(X) == g & neighbors(star[2]) == {O}
    past = [add(sub(times(-1, X), Y), times(j, Z)) for j in range(17)]
    full = g | set(past) | {times(-1, X)}
    frames = [(times(-1, Z), u, v) for u, v in product(STEPS, repeat=2)]
    frame, = [f for f in frames if advance(advance(f, 0, 4), 4, 3) == FRAME]
    assert walk(full, past[-1], frame, [0]*17+[4, 3]) == (g, O, FRAME)
    for j, t in ((3, 4), (1, 3)):
        h, site, _ = walk(g, O, FRAME, [3, j, t])
        assert site == x and a <= h and (y in h) == (j == 1)

    @cache
    def count(h):
        if not h:
            return 1
        u = min(h, key=lambda v: (v[1], v[0], v[2]))
        return count(h-{u}) + count(h-{u}-neighbors(u))

    tip = add(y, times(n, Z))
    def score(h):
        assert tip in h
        return (-1)**norm(tip)*F(count(h-{tip}-neighbors(tip)), count(h))
    def p(h, u):
        return F(count(h-{u}-neighbors(u)), count(h))

    h = g-{O}
    change = score(h-set(star))-score(h)
    assert change > 0
    action, corner = {}, {}
    for u in star:
        rest = h-{u}
        action[u] = (score(rest)-score(h))/change
        if u in (Z, Y):
            before = rest-{y} if u == Z else rest
            corner[u] = p(h, u)*(score(before)-score(before-{x}))/change
        h = rest
    assert action[X] == action[star[2]] == corner[Z] == 0
    assert action[Y] == corner[Y] > 0 and action[Z] > 0
    assert sum(action.values()) == 1
    t = 1
    for _ in range(n):
        t = F(1, 1+t)
    flow = check_order([1, 3, 0, 0], (2, 1, 3, 0), (1, t/2, t/2, t*t/2), (0, 0, 1, 1))
    assert action[Y] == flow[0]/(flow[0]+flow[1])
    count.cache_clear()
    return action[Y], action[Z], corner[Z]


if __name__ == "__main__":
    tables()
    out = [example(n) for n in range(1, 34)]
    print("Conditional cutoff at 33 lengths, first shares and competing corner mass", *out[0])
    assert out[0] == (F(3, 23), F(20, 23), 0)
    assert F("0.14") < out[-1][0] < F("0.15")
    print("Final one-exit share between 0.14 and 0.15")
