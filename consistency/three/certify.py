"""Read the local3 integer witness independently of its subset DP or symmetry reduction."""
from itertools import permutations,product
from fractions import Fraction
from pathlib import Path
import sys
assert __debug__
def radius(x):
    return sum(abs(t) for t in x)
def displace(x,a):
    return tuple(p-q for p,q in zip(x,a))
v=(0,0,0)
ball=sorted((x for x in product(range(-3,4),repeat=3) if 1<=radius(x)<=3),key=lambda x:(radius(x),x))
assert len(ball)==62
bit={p:1<<i for i,p in enumerate(ball)}
def unpack(mask):
    return [p for p in ball if bit[p]&mask]
rotations=[[bit[tuple(p[i]*s for i,s in zip(o,sign))] for p in ball]
           for o in permutations(range(3)) for sign in product((-1,1),repeat=3)]
data=[tuple(map(int,l.split())) for l in Path(sys.argv[1]).read_text().splitlines()]
assert len(data)==25073 and len(set(m for m,*_ in data))==len(data)
orbits={}
for m,occ,tot,w in data:
    assert 0<=m<1<<62 and 0<occ<tot and 0<=w<=10**9
    idx=[k for k in range(len(ball)) if m>>k&1]
    for perm in rotations:
        equivalent=sum(perm[k] for k in idx)
        assert orbits.setdefault(equivalent,m)==m
def canonical(mask):
    idx=[i for i in range(62) if mask>>i&1]
    return min(sum(r[i] for i in idx) for r in rotations)
odd={m:Fraction(a,b) for m,a,b in (map(int,l.split()) for l in Path(sys.argv[2]).read_text().splitlines())}
assert len(odd)==108 and all(0<x<Fraction(1,2) for x in odd.values())
def critical_test(d,c):
    return (d-c)**(d+1)<=c*(d+1)**(d+1)
def on_bands(d,c,lo,hi):
    assert 0<lo<=hi<=Fraction(1,2)
    for x,sign in [(lo,1),(hi,-1)]:
        q=x/(1-x)
        assert sign*(d**d-q*(d+1+q)**d)>=0
        assert max(0,1-c/(d*x))**d<=q
def check(mode,goal,source):
    W={s:(w,C,e) for s,w,C,e in (map(int,l.split()) for l in Path(source).read_text().splitlines())}
    assert len(W)==len(data) and all(0<w<=10**8 for w,_,_ in W.values())
    high=set()
    largest=Fraction(0)
    constrained=0
    for m,occ,tot,_ in data:
        w,C,e=W[m]
        N=[j for j in range(6) if not m>>j&1]
        H=unpack(m)+[v]
        d=len(N)
        assert 0<C<=10**7 and 0<=e<8**d
        c=Fraction(C,10**7)
        if d>=5:
            key=canonical(m&~((1<<24)-64))
            high.add(key)
            L,B=odd[key],Fraction(occ,tot)
            assert L<=B
        if d and not critical_test(d,c):
            assert d>=5
            r=Fraction(mode,1000)
            on_bands(d,c,L+r*(B-L),B-r*(B-L))
            constrained+=1
        Z=0
        for _ in range(d):
            j=e&7
            e>>=3
            N.remove(j)
            a=ball[j]
            child=orbits[sum(bit.get(displace(y,a),0) for y in H)]
            H.append(a)
            Z+=W[child][0]
        assert not N and Z*c<goal**2*w
        largest=max(largest,Z*c/w)
    assert high==odd.keys()
    print('verified',mode,'shapes',len(W),'directed masks',len(orbits),'need bands',constrained,'max squared',largest,'strictly below',goal,'squared')
if __name__=='__main__':
    check(0,Fraction(95,100),sys.argv[3])
    check(150,Fraction(998,1000),sys.argv[4])
