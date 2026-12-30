"""Sharp lower bound on a continued turning jump around an intact square."""
from fractions import Fraction as F
from verify import (D, A, B, TOUCH, X, Y, Z, O, add, sub, mul, norm,
                    neighbors, read_coefficients, subsets, bits, points,
                    claimed, history, advance, directions, deleted, FRAME)
from sharp import potential, connected, route

if not __debug__:
    raise RuntimeError('Assertions required')

b = sub(Z, Y)
t = sub(b, Y)
q = 184320


def test_charges(coeff):
    # All other l,h and U have V < -184374 by verify.py.
    visible = next(iter(claimed(3, 1)))
    cover = {s: bits(set().union(*(neighbors(e) for i, e in enumerate(D) if s >> i & 1)))
             for s in subsets(29)}
    terms = [(0, coeff[0])] + [(m, coeff[s]) for s, m in cover.items()]

    def totals(u):
        d = n = 0
        for mask, value in terms:
            w = 1 << (u & ~mask).bit_count()
            d += w
            n -= w*value
        return n, d

    def loss(u):
        n, d = totals(u)
        return n-q*d

    assert totals(A) == (22110786, 120) and totals(A ^ bits({b})) == (14863810, 80)
    assert loss(A) == -7614
    assert all(loss(u) > 0 for u in subsets(visible) if u != A)
    extra = min(loss(u) for u in subsets(visible) if u & A == A and u not in (A, B))
    assert extra == 421176 > 31*7614
    assert loss(B) == 59071 > 31*226
    third = {x for a in points(A) for x in neighbors(a) if norm(x) == 3}
    choices = {}
    for x in third:
        k = 6-len(neighbors(x) & points(visible))
        choices[x] = F(loss(A & ~bits(neighbors(x))), 1 << k)
    assert len(choices) == 12 and choices.pop(t) == F(118210,16) > 7388
    assert min(choices.values()) > 7614
    assert 7388+226 == 7614
    print('Loss for a second extra', extra, 'loss for -2Y', loss(B))
    print('Cost per preimage at t', F(118210, 16), 'elsewhere at least', min(choices.values()))
    # After the charges the only possible shared corner is b.
    for u in (A,B):
        assert (u & TOUCH[3]).bit_count() == 4
        assert [(i, j, p) for i in (0, 2, 3, 4) for j in (0, 2, 3, 4) if i < j
                for p in points(u) if p in neighbors(D[i]) & neighbors(D[j])] == [(2, 3, b)]


def arithmetic():
    # s=2r at the minimum, with 8s^2+31s=2.
    lo, hi = F(63476324197765, 10**15), F(63476324197766, 10**15)
    assert 8*lo**2 + 31*lo < 2 < 8*hi**2 + 31*hi
    def rise(s):
        return (22110786 + 14863810*s)/(120 + 80*s)
    assert 14863810*120 > 22110786*80
    assert F('184319.11684210') < rise(lo) < rise(hi) < F('184319.11684211')
    bound = F(7614, 118210)
    assert rise(bound) == q and hi < bound
    def share(s):
        return (13+9*s)/(15+10*s)
    assert F('0.868') < share(lo) < share(bound) < F('0.869')
    print('Sharp rise in (184319.11684210, 184319.11684211)')
    print('Direct share at the open endpoint', share(bound))


def witness(n, coeff):
    core = {O, X, D[2], Z, D[4]} | points(A)
    exterior = set()
    for i in range(2, n+1):
        u = sub(Z, mul(i, Y))
        exterior.add(u)
        if i % 2 == 0:
            lateral = {X, mul(-1,X), Z, mul(-1,Z)}
            if i == 2:
                lateral.remove(mul(-1,Z))
            exterior.update(add(u, e) for e in lateral)
    g = frozenset(core | exterior)
    assert not history((0, 0, 0, 4, 3), True) & g
    assert bits(g) == A
    assert {(a, v) for a in core for v in neighbors(a) & exterior} == {(b, t)}
    for i in range(2, n+1):
        u = sub(Z, mul(i, Y))
        spine = {add(u,Y)} | ({sub(u,Y)} if i<n else set())
        leaves = (neighbors(u) & g)-spine
        assert spine <= g and len(leaves) == (0 if i%2 else (3 if i==2 else 4))
        assert all(neighbors(w) & g == {u} for w in leaves)

    def run(j):
        f, l, pos, graph = FRAME, 3, O, g
        symbols = []
        for v in [D[j], b, t] + [sub(Z,mul(i,Y)) for i in range(3,n+1)]:
            symbol = directions(f).index(sub(v,pos))
            symbols.append(symbol)
            graph -= deleted(pos,f,l,symbol)
            graph = connected(graph, v)
            if v == t:
                assert graph == exterior
            f, l, pos = advance(f,l,symbol),symbol,v
        return route(g,symbols[:3]), symbols[:3]

    (path2, m2, g2), short = run(2)
    (path3, m3, g3), other = run(3)
    assert path2 == [O, D[2], b, t] and path3 == [O, Z, b, t]
    assert g2 == g3 == exterior
    (p,c),(p2,c2),(p2b,c2b),(pt,ct) = m2
    _,(p3,c3),(p3b,c3b),_ = m3
    s = pt/(1-pt)
    v = potential(g,coeff)
    assert v == -(22110786+14863810*s)/(120+80*s) > -q
    assert p == (2+s)/(15+10*s)
    assert p2 == (1+s)/(3+2*s) and p3 == (1+s)/(13+9*s)
    assert p2b == 1/(2+s) and p3b == 1/(3+2*s)
    assert c2b == 1+pt*ct and c3b == F(3,2)+pt*ct
    assert c2 == 1+p2b*c2b and c3 == F(5,2)+p3b*c3b
    assert c == 2+p2*c2+p3*c3
    weight = p*(p2*p2b+p3*p3b)
    assert weight == (1+s)/((3+2*s)*(13+9*s)) <= F(1,39)
    ratio = p2*p2b/(p2*p2b+p3*p3b)
    assert ratio == (13+9*s)/(15+10*s)
    if n == 3:
        print('Routes', short, other, 'odds', s, 'rise', -v, 'share', ratio)


if __name__ == '__main__':
    coeff = read_coefficients()[3,4]
    test_charges(coeff)
    arithmetic()
    for n in range(3,34):
        witness(n, coeff)
    print('Both deletions, terminal graphs and derivative checks through depth', n)
