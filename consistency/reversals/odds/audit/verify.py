"""Exact independent validation of the unit-activity mixture. No other code imported."""
from fractions import Fraction as Q
from itertools import product, combinations
from functools import cache

O = (0,0,0)
def offset(a,b):
    return tuple(i+j for i,j in zip(a,b))
def dist(a,b=O):
    return sum(abs(i-j) for i,j in zip(a,b))
def shell(n):
    return {a for a in product(range(-n,n+1),repeat=3) if dist(a)==n}
def adjacent(v):
    return {offset(v,d) for d in axes}
def outward(A,n):
    return shell(n) & set().union(*(adjacent(v) for v in A))
def ball(G,r):
    B = {c}
    for k in range(r):
        B |= G & set().union(*(adjacent(v) for v in B))
    return B
def child_trans(v):
    a,b,d = v
    return (b,-1-a,-d)  # bit 2 set
axes = shell(1)
c = (0,-1,0)
back = (-1,0,0)
hole = (0,0,-2)
B1 = axes - {back}
V2 = outward(B1,2)
D = adjacent(c)-{O}
R = V2-{hole}-D
U = outward(D,3)
W = outward(R|{hole},3)-U
H = outward(U,4)
T = {v for i,v in enumerate(sorted(H)) if (32967745>>i)&1}
L = outward(T,5)
g = (0,3,0)
core = {O}|B1|D|R|U|T
source = (core|{g},core|W|L)
G = tuple(S-{O,(1,0,0),(0,0,-1)} for S in source)
order = tuple(map(child_trans, [(0,-1,0),(1,0,0),(0,0,-1),(0,0,1),(0,1,0)]))
outer2 = ball(G[0],2)-ball(G[0],1)
outer3 = ball(G[0],3)-ball(G[0],2)
x,u,y = (-3,-1,0),(-2,-1,0),(3,-1,0)
v = child_trans((0,-1,0))
far = sorted(w for w in outer2 if dist(w,u)==4)
pairs = list(combinations(far,2))

def check_regions():
    assert (32262998>>2)&1
    assert len(V2)==17 and len(R)==11 and D==set(order)
    assert [len(A) for A in (U,W,H,T,L) ]==[13,24,25,12,27]
    assert [len(A) for A in G] == [45,95] and G[0]<G[1]
    assert all(dist(w)%2==1 and dist(w,c)>=4 for w in G[1]-G[0])
    assert ball(G[0],3)==ball(G[1],3)
    assert len(outer2)==14 and outer2==U|{(0,0,1)}
    assert len(pairs)==45 and adjacent(u)&D=={v} and u==child_trans((0,-2,0))
    assert adjacent(u)&G[0]=={v,x}
    assert x in outer3 and y in outer3 and dist(x,y)==6
    assert adjacent(x)&G[0]=={u}
    leaves = (adjacent(x)&G[1])-{u}
    assert len(leaves)==4 and all(adjacent(w)&G[1]=={x} for w in leaves)
    for S,graph in zip(source,G):
        prefix = {(-k,0,0) for k in range(1,8)}
        ray = {(0,k,0) for k in range(4,8)}
        assert all(dist(w)<=5 for w in S)
        assert not prefix&S and not ray&S and adjacent((0,4,0))&S=={g}
        assert all(not (adjacent(w)&S) for w in ray-{(0,4,0)})
        assert graph == ((S|prefix)-prefix)-{O,(1,0,0),(0,0,-1)}
        path = [c,(0,-1,1),(0,0,1),(0,1,1),(0,1,0),(0,2,0),g]+sorted(ray)
        assert set(path)<=graph|ray
        assert all((dist(a,b)==1)==(j==i+1) for (i,a),(j,b) in combinations(enumerate(path),2))
        assert all((adjacent(w)&G[0])==(adjacent(w)&G[1]) for w in ball(graph,2))
        print("graph",len(graph),"edges",sum(len(adjacent(w)&graph) for w in graph)//2,
              "balls",*[len(ball(graph,r)) for r in range(1,5)])
    print("x neighbours", sorted(leaves), "original degree",len(adjacent(u)&G[0]))

def counter(graph):
    verts = sorted(graph)
    n = len(verts)
    bit = {w:1<<i for i,w in enumerate(verts)}
    neigh = [sum(bit[a] for a in adjacent(w)&graph) for w in verts]
    @cache
    def Z(A):
        if not A:
            return 1
        a = A & -A
        N = neigh[a.bit_length()-1]
        return Z(A^a) + Z((A^a)&~N)
    def count(ones=(), zeros=()):
        A = (1<<n)-1
        for w in zeros:
            A &= ~bit[w]
        for w in ones:
            if not A&bit[w]:
                return 0
            A &= ~(bit[w]|neigh[bit[w].bit_length()-1])
        return Z(A)
    return count,Z.cache_info


# Arithmetic in Z[r], with r the odds at the first site of the detached ray.
def add(*polys):
    return tuple(sum(p[j] for p in polys if j<len(p)) for j in range(max(map(len,polys))))
def times(a,p):
    return tuple(a*i for i in p)
def sub(p,q):
    return add(p,times(-1,q))
def mul(p,q,*rest):
    r = [0]*(len(p)+len(q)-1)
    for j,a in enumerate(p):
        for k,b in enumerate(q):
            r[j+k]+=a*b
    return mul(r,*rest) if rest else tuple(r)
def positive(p):
    return min(p)>0
def quotient(a,b,lo,hi):
    assert len(a)==len(b) and positive(b)
    ratios = [Q(m,n) for m,n in zip(a,b)]
    assert lo<min(ratios)<=max(ratios)<hi,ratios
    return min(ratios),max(ratios)
def report(title,bounds):
    print(title,*(f'{float(q):.12f}' for q in bounds))
def Vnum(F):
    return add(times(-200206,F()),times(994072,F([order[4]])),times(-483356,F([order[3]])))
def Cpair(F):
    E=[F([], [c,*order[:i]]) for i in range(6)]
    assert E[-1]==F([c]) and add(E[0],E[5])==F()
    nom = mul(E[5],add(*(mul(sub(E[i],E[i+1]),*(E[:i]+E[i+1:5])) for i in range(5))))
    den = mul(F(),*E[:5])
    return nom,den

def run():
    counter_list=[counter(graph) for graph in G]
    def extend(C):
        return lambda one=(),zero=(): (C(one,zero), C(one,[g,*zero]))
    P,M = [extend(h) for h,_ in counter_list]
    s,t=sub(times(230,M()),Vnum(M)),sub(Vnum(P),times(230,P()))
    assert positive(s) and positive(t)
    for name,F in [('small',P),('large',M)]:
        print(name,'partition',F(),'potential sum',Vnum(F))
        report(name+' C',quotient(*Cpair(F),Q(0),Q(1)))
    def mix(*args):
        return add(mul(s,P(*args)),mul(t,M(*args)))
    assert Vnum(mix)==times(230,mix()) and positive(Vnum(P)) and max(Vnum(M))<0
    report('mixture C',quotient(*Cpair(mix),Q('0.24585368'),Q('0.24585382')))
    def odds(w,one,zero):
        return mix([w,*one],zero),mix(one,[w,*zero])

    # In this pair of regions the old query u has exactly one neighbor beyond v.
    bounds=[quotient(*odds(u,sites,[v]),Q(1,2),Q(32,33)) for sites in pairs]
    report('45 original odds', (min(a for a,b in bounds),max(b for a,b in bounds)))
    # Deeper odds computed with the pins, then again via occupation moments.
    a,b=odds(x,[y],[u])
    assert a==mix([x,y]) and b==sub(sub(mix([y]),mix([u,y])),a)
    assert Q(a[0],b[0])==Q(25357934094200176440709861423507,25992026669837111719989240548857)
    report('deeper odds', quotient(a,b,Q('0.9755'),Q('0.9757')))

    w=(-1,-2,0)
    d=(0,-2,0)
    q=(-1,-1,1)
    h=(0,-1,1)
    A,B=order[-1],order[-2]
    f=(2,-1,0)
    z=(-1,-2,1)
    assert {w,v,d,q,h,A,B,f}<=ball(G[0],2)
    assert adjacent(q)&adjacent(w)=={v,z}
    assert all(adjacent(w)&graph=={v,d,z} for graph in G)
    assert dist(A,z)==4 and dist(f,z)==5
    a,b=odds(w,[q],[d])
    assert positive(a) and a==b
    print('radius two forced equality verified')
    for tag,pin,lo,hi in [
        ('high', [h,f],'0.7056','0.7058'),
        ('low', [h,A],'0.5092','0.5093'),
        ('five-moment alternative',[h,A,B],'0.5057','0.5058')]:
        a,b=odds(w,pin,[v,d])
        assert a==mix([w,*pin])
        assert add(a,b)==add(mix(pin),times(-1,mix([v,*pin])),times(-1,mix([d,*pin])),mix([d,v,*pin]))
        report('radius two '+tag, quotient(a,b,Q(lo),Q(hi)))
    assert Q('0.7056')>Q(2,3) and Q('0.5093')<1/(1+Q(32,33)**2)
    assert Q(1,2)<Q('0.5057')<Q('0.5058')<Q(33,65)
    # Pair moments suffice. Capital letters below stand for unnormalised masses.
    r0=(0,-2,1)
    a0,b0,e=(-2,-2,1),(-1,-3,1),(-1,-2,2)
    assert adjacent(z)=={w,q,r0,a0,b0,e}
    assert adjacent(h)&adjacent(z)=={q,r0}
    assert {q,r0,w,f,h,d,v}<=ball(G[0],2)
    assert adjacent(r0)&adjacent(w)=={d,z}
    assert dist(d,q)==dist(v,r0)==3 and dist(d,f)>=2 and dist(v,f)>=2
    for l in (a0,b0):
        assert len((adjacent(l)&adjacent(w))-{z})==1
        assert not (adjacent(l)&{v,d,q,r0})
        assert not (adjacent(l)&adjacent(w)&{v,d})
    common = [(adjacent(e)&adjacent(o))-{z} for o in (q,r0)]
    assert [len(p) for p in common]==[1,1] and not (common[0]&common[1])
    assert not (adjacent(e)&{v,d,q,r0})
    assert mix([q])==add(mix([d,q]),times(2,mix([w,q])))
    def m(*sites):
        assert 1<=len(sites)<=2
        return mix(sites)
    H,W,V,D0=m(h),m(w,h),m(v,h),m(d,h)
    G0=sub(H,W)
    assert positive(sub(G0,V)) and positive(sub(G0,D0))
    report('pair upper h',quotient(mul(W,G0),mul(sub(G0,V),sub(G0,D0)),Q('0.5261'),Q('0.527')))
    F,W,V,D0=m(f),m(w,f),m(v,f),m(d,f)
    upper_den=add(mul(sub(F,add(W,V,D0)),m(d)),mul(m(v,d),D0))
    report('pair lower f',quotient(mul(W,m(d)),upper_den,Q('0.9228'),Q('0.9235')))
    R=times(65,W)
    vac=[sub(R,times(32,m(t0,f))) for t0 in (q,r0)]
    assert all(map(positive,vac))
    report('pair lower joint vacancy',quotient(mul(*vac),mul(R,R),Q('0.2875'),Q('0.288')))
    assert Q('0.527') < 1/(1+max(Q(16,17)**2,Q(8,9)*Q(32,33)))
    min_s=1/(1+Q(32,33)**4)
    min_e=1/(1+Q(16,17)**2*Q(32,33)**3)
    high_cap=1/(1+Q('0.2875')*min_s*min_e)
    assert max(Q(8,9),high_cap)<Q('0.922162')<Q('0.9228')
    print('physical alternative at f',float(high_cap))
    print('residual graphs',*[info().currsize for _,info in counter_list])
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    check_regions()
    run()
