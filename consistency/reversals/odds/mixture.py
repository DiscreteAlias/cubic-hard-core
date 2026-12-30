"""Two nested physical regions and the law obtained by averaging their projections."""
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import prod

if not __debug__:
    raise RuntimeError("assertions required")


def dist(x, y=(0,0,0)):
    return sum(abs(a-b) for a,b in zip(x,y))


def shell(d):
    return [v for v in product(range(-d,d+1), repeat=3) if dist(v)==d]


def near(v, sites):
    return sum(1 << j for j,x in enumerate(sites) if dist(v,x)==1)


def blocks(part, sites):
    b = [0]
    for v in part:
        row = near(v,sites)
        b += [j | row for j in b]
    return b


X,Y,C,Z,NZ = (1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)
D = [(0,-2,0),(1,-1,0),(-1,-1,0),(0,-1,-1),(0,-1,1)]
R = [v for v in shell(2) if v not in D and v not in [(-2,0,0),(0,0,-2)]]
U = [v for v in shell(3) if near(v,D)]
W = [v for v in shell(3) if not near(v,D) and near(v,R+[(0,0,-2)])]
H = [v for v in shell(4) if near(v,U)]
T = [v for i,v in enumerate(H) if 32967745 >> i & 1]
L = [v for v in shell(5) if near(v,T)]
V = U+[Z]
assert list(map(len,[D,R,U,W,H,T])) == [5,11,13,24,25,12]
assert len(L) == 27
assert W[14] == (0,3,0)
common = [C,Y]+D+R+V+T
regions = [common+[W[14]], common+W+L]
assert all(dist(C,v) >= 4 and dist(v)%2 for v in set(regions[1])-set(regions[0]))
assert all({v for v in region if dist(C,v)==2 and near(v,D)} == set(V) for region in regions)
assert all({v for v in region if dist(C,v)==1} == set(D) for region in regions)
path = [C,D[4],Z,(0,1,1),Y,(0,2,0),W[14]]
assert set(path) <= set(regions[0])
assert all((dist(path[i],path[j])==1)==(j==i+1) for i,j in combinations(range(len(path)),2))
for j in range(4,8):
    assert {v for v in regions[1] if dist(v,(0,j,0))==1} == ({W[14]} if j==4 else set())


def supersets(arr):
    k = 1
    while k < len(arr):
        for start in range(0,len(arr),2*k):
            for j in range(start,start+k):
                arr[j] += arr[j+k]
        k *= 2


def counts(big):
    # Fix occupations on R and T. Eliminate W, leaves and the later sibling Y.
    w = W if big else [W[14]]
    fifth = L if big else []
    rV,rW,rY = (blocks(R,s) for s in [V,w,[Y]])
    tV,tW,tL = (blocks(T,s) for s in [V,w,fifth])
    ray = 1 << w.index(W[14])
    n = 1<<len(V)
    a,b = [0]*n,[0]*n
    rows = [(rv,rw,1-ry) for rv,rw,ry in zip(rV,rW,rY)]
    # Total count by occupied T for a separate conditional test.
    centers = sum_by_shell()
    occupied = [[0]*len(tV) for _ in range(2)]
    for j,(tv,tw,tl) in enumerate(zip(tV,tW,tL)):
        za = zb = 0
        fv = (n-1)^tv
        fw = ((1<<len(w))-1)^tw
        l = len(fifth)-tl.bit_count()
        for rv,rw,y in rows:
            i = fv & ~rv
            f = fw & ~rw
            power = l+y+f.bit_count()
            ray_power = power - bool(f&ray)
            a[i] += 1 << power
            b[i] += 1 << ray_power
            za += centers[i] << power
            zb += centers[i] << ray_power
        occupied[0][j] = za
        occupied[1][j] = zb

    # Convert available sets to weights of exact occupied sets on V.
    for arr in (a,b,*occupied):
        supersets(arr)
    assert all(z[0] == data(x)[2] for x,z in zip((a,b),occupied))
    return (a,b), occupied


def sum_by_shell():
    # Each occupied set of V leaves the center alone or any free D subset.
    z = [1+(1 << (5-m.bit_count())) for m in ban]
    k = 1
    while k < len(z):
        for start in range(0,len(z),2*k):
            for j in range(start,start+k):
                z[j+k] += z[j]
        k *= 2
    return z


ban = blocks(V,D)
prefix = [0,4,5,21,29,31]


def data(weight):
    e = [0]*6
    ma = mb = 0
    for i,w in enumerate(weight):
        free = 31^ban[i]
        for j,m in enumerate(prefix):
            e[j] += w << (free & ~m).bit_count()
        mass = w << free.bit_count()
        if free & 2:
            ma += mass//2
        if free & 8:
            mb += mass//2
    z = e[0]+e[5]
    n = -200206*z + 994072*ma - 483356*mb
    return e,n,z


def coefficient(e):
    p = F(e[5],e[0]+e[5])
    pi = [1-F(y,x) for x,y in zip(e,e[1:])]
    assert prod(1-u for u in pi) == p/(1-p)
    return p*sum(pi)



def mul(x,y):
    a = [0]*(len(x)+len(y)-1)
    for i,b in enumerate(x):
        for j,c in enumerate(y):
            a[i+j] += b*c
    return a


def add(x,y):
    return [a+b for a,b in zip(x,y,strict=True)]


def subtract(x,y):
    return [a-b for a,b in zip(x,y,strict=True)]


def proof(pos,P,neg,N):
    a,b = map(data,pos)
    c,d = map(data,neg)
    s = [230*z-n for e,n,z in (c,d)]
    t = [n-230*z for e,n,z in (a,b)]
    assert min(s+t)>0
    # The coefficients s,t multiply UNNORMALIZED masses.
    def mix(x,y):
        return add(mul(s,x),mul(t,y))
    E = [mix([a[0][i],b[0][i]],[c[0][i],d[0][i]]) for i in range(6)]
    z = add(E[0],E[5])
    assert mix([a[1],b[1]],[c[1],d[1]]) == [230*v for v in z]
    denominator = reduce(mul,[z,*E[:5]])
    numerator = [0]*13
    for i in range(5):
        part = [E[5],subtract(E[i],E[i+1])]+[E[j] for j in range(5) if j!=i]
        numerator = add(numerator,reduce(mul,part))
    assert min(denominator)>0
    assert all(24585*y<100000*x<24586*y for x,y in zip(numerator,denominator))
    print("Coefficient bounds for all ray lengths PASS")
    for e,n,z in (a,b,c,d):
        print("component", e, "potential", F(n,z), "coefficient", float(coefficient(e)))

    # A test one layer farther out. Only T[0] touches its additional neighbors.
    x,y = T[0],T[11]
    assert (x,y,U[0]) == ((-3,-1,0),(3,-1,0),(-2,-1,0))
    extra = [v for v in regions[1] if dist(x,v)==1 and v!=U[0]]
    assert all(dist(C,v) >= 4 for v in extra) and len(extra)==4
    assert all(v in L and near(v,regions[1])==1<<regions[1].index(x) for v in extra)
    assert [v for v in regions[0] if dist(x,v)==1] == [U[0]]
    ix = (1<<11)|1
    on = mix([p[ix] for p in P],[n[ix] for n in N])
    off = mix([p[ix] for p in P],[16*n[ix] for n in N])
    assert all(9755*b < 10000*a < 9757*b for a,b in zip(on,off))
    print("Deeper pin odds",F(on[0],off[0]),"uniform bounds (.9755,.9757) PASS")

    # The previous test at shell two with all remote pairs.
    assert all({v for v in reg if dist(v,U[0])==1} == {x,D[2]} for reg in regions)
    far = [j for j,v in enumerate(V) if dist(v,U[0])==4]
    assert len(far)==10
    def odds_mass(w,pair):
        on = off = 0
        for i,v in enumerate(w):
            if (i & pair)==pair:
                k = v << ((31^ban[i]) & ~4).bit_count()
                if i & 1:
                    on += k
                else:
                    off += k
        return on,off
    for i,j in combinations(far,2):
        m = (1<<i)|(1<<j)
        A,B,C0,D0 = (odds_mass(w,m) for w in (*pos,*neg))
        num,den = [mix([A[k],B[k]],[C0[k],D0[k]]) for k in range(2)]
        assert all(0<b<=2*a and 33*a<=32*b for a,b in zip(num,den))
    print("All 45 earlier odds tests PASS")


if __name__ == "__main__":
    proof(*counts(False),*counts(True))
