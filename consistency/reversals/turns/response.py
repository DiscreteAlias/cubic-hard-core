"""Exact finite checks for the branch comparisons and an example with a zero arm."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Enable assertions")


def add(a, b):
    return tuple(i+j for i, j in zip(a,b))


def mul(t, a):
    return tuple(i*t for i in a)


def adjacent(a, b):
    return sum(abs(i-j) for i,j in zip(a,b)) == 1


O, X, Y, Z = (0,0,0), (1,0,0), (0,1,0), (0,0,1)
STEPS = (X,Y,mul(-1,Y),Z,mul(-1,Z),mul(-1,X))


def counter(points, mark=None):
    # Bit masks. The test field is staggered on all sites or a singleton.
    neighbors = [sum(1 << j for j,b in enumerate(points) if adjacent(a,b)) for a in points]
    sign = [(-1 if sum(a)%2 else 1) for a in points]
    field = [s*int(mark is None or i == mark) for i,s in enumerate(sign)]

    @cache
    def count(g):
        if not g:
            return 1, 0
        u = (g & -g).bit_length()-1
        h = g ^ (1 << u)
        a, b = count(h)
        c, d = count(h & ~neighbors[u])
        return a+c, b+d+field[u]*c

    @cache
    def message(g, u):
        assert g & (1 << u)
        z, dz = count(g)
        a, da = count(g ^ (1 << u))
        p = F(z-a,z)
        r = sign[u]*(F(dz,z)-F(da,a))
        assert 0 < p <= F(1,2) and r >= 0
        return p, r  # Occupation, absolute derivative of log vacancy.

    return neighbors, count, message


def submasks(m):
    a = m
    while True:
        yield a
        if not a:
            return
        a = (a-1) & m


def check_graph(points):
    # Compare all first-step orders. Independently vary both second-step prefixes.
    ns, count, msg = counter(points)
    g = (1 << len(points))-1
    assert ns[0] == 30 and len(points) == len(set(points))
    p, response = msg(g,0)
    C = response/p
    patterns = trials = five = 0

    @cache
    def after(a, child, x):
        prob, _ = msg(a,child)
        h = a ^ (1 << child)
        return [prob*msg(h ^ prior,x)[1] for prior in submasks(ns[child] & h & ~(1 << x))]

    for order in permutations(range(1,5)):
        at, weight = {}, {}
        h = g ^ 1
        for i in order:
            at[i] = h
            weight[i] = msg(h,i)[1]
            h ^= 1 << i
        assert sum(weight.values()) == C-1
        for l,r in combinations(range(4),2):
            i,k = order[l],order[r]
            meet = ns[i] & ns[k] & ~1
            if not meet:
                continue
            assert meet.bit_count() == 1
            x = meet.bit_length()-1
            H = at[i]
            G = H ^ (1 << i)
            K = at[k]
            p = msg(H,i)[0]
            q,R = msg(G,x)
            u,Rk = msg(G,k)
            beta = F(count(K)[0],count(G)[0])
            A = after(H,i,x)
            B = after(K,k,x)
            patterns += 1
            trials += len(A)*len(B)
            five += ((ns[i] & H).bit_count()==5 and r-l==3)
            assert (1-q)*R >= max(A)/(1-p)
            assert (1-q)*R >= beta*(1+q)*max(B)
            assert weight[i] >= p*R
            assert p*beta*(1+q)/(1-q) >= F(17,642)
            assert weight[i] >= F(17,642)*max(B)
            assert sum(weight[j] for j in order[l+1:r+1]) >= Rk >= u*R/(1-u)
            if (ns[i]&H).bit_count() <= 3:
                assert Rk >= F(149,2176)*max(A)
    return patterns, trials, five


def finite_tests():
    totals = [0,0,0]
    graphs = 0
    def test(points):
        nonlocal graphs
        graphs += 1
        for j,x in enumerate(check_graph(points)):
            totals[j] += x
    # All induced subsets of a 3 by 2 by 2 box containing a full four-child star.
    star = [O, X, mul(-1,X), Y, Z]
    optional = sorted(set(product((-1,0,1),(0,1),(0,1))) - set(star))
    for mask in range(1 << len(optional)):
        test(star+[p for j,p in enumerate(optional) if mask >> j & 1])
    # Include every five-exit case at a selected first child, with all other
    # visible sites omitted unless shared with those five exits.
    for h in STEPS[:5]:
        star = [O]+[v for v in STEPS[:5] if h != v]
        for i in star[1:]:
            test(star+sorted({add(i,a) for a in STEPS}-{O}))
    assert graphs == 148 and totals[2] > 0
    print("Graphs, ordered squares, prefix pairs, five-exit extreme cases", graphs, *totals)
    for u,v in [(F(1,2),F(1)),(F(1),F(1,2)),(F(1),F(1)),(F(2,3),F(2,3))]:
        for q in (F(1,33),F(1,2)):
            assert 16/(u*v)+2*(1-q)/u <= 39-3*q
    q = F(1,33)
    assert (1+q)/(39-3*q) == F(17,642)
    q = F(16,33)
    assert (1+(1-q)/4)/(16+q) == F(149,2176)
    assert F(17,659*6147) > F(1,238300)


def example():
    i,m,k = mul(-1,Y),X,mul(-1,Z)
    x = add(i,k)
    core = [O,i,m,k,Z,x,add(m,k),add(m,x)]
    pairs = [(a,b) for a,b in combinations(range(8),2) if adjacent(core[a],core[b])]
    assert pairs == [(0,1),(0,2),(0,3),(0,4),(1,5),(2,6),(3,5),(3,6),(5,7),(6,7)]
    legal = [w for w in product((0,1),repeat=8) if all(not (w[a] and w[b]) for a,b in pairs)]

    def table(event):
        return tuple(sum(event(w) and not (r*w[2] or s*w[5]) for w in legal)
                     for r,s in ((0,0),(1,0),(0,1),(1,1)))
    assert table(lambda w: not w[0]) == (42,24,36,20)
    assert table(lambda w: w[0]) == (5,5,3,3)
    assert table(lambda w: not w[0] and not w[1]) == (24,14,18,10)

    def odds(length):
        z = F(0)
        for _ in range(length):
            z = 1/(1+z)
        return z

    for n in (1,2,3,5,9,13,21):
        # Interleave sites at equal depths for the deletion recursion.
        pts = core + [p for a in range(1,n+1) for p in (mul(a+1,X),add(x,mul(-a,Y)))]
        ns, count, msg = counter(pts, len(pts)-2)
        assert sum(b.bit_count() for b in ns) == 2*(10+2*n)
        g = (1 << len(pts))-1
        p, R = msg(g,0)
        C = R/p
        assert C > 0
        a = []
        g -= 1
        for j in range(1,5):
            a.append(msg(g,j)[1]/C)
            if j == 1:
                assert ns[j]&g == 1<<5
                assert a[0] == msg(g,1)[0]*msg(g ^ 2,5)[1]/C
            g ^= 1<<j
        r = s = odds(n)
        assert a[0] == 12*(1+r)*(1+s)/((24+14*r+18*s+10*r*s)*(18+16*s))
        assert 0 < a[0] < 1 and a[0]+a[1] == 1 and a[2:] == [0,0]
        print("Ray length", n, "early share", a[0], "late share", a[2])


if __name__ == "__main__":
    finite_tests()
    example()
