"""Next-layer comparison and single-pin deletions. Positive branch at a tip is vacancy."""
import leaders as L
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys,second as S
X={p for p in L.window if L.distance(p)==3}
q=(3,0,0)
On=tuple(sorted({p for p in X if max(map(abs,p))==3 or p[0]==2}-{q}))
a=(-1,0,1);b=(-1,0,-1)
E=tuple(sorted((*On,a,b)))
assert len(E)==11 and len(On)==9
assert all(L.distance(x,y)>1 for x in E+(q,L.origin) for y in E+(q,L.origin) if x!=y)
def tags():
    # q and the occupied pins define an orbit of comparisons. Orbit reps of the deleted pins.
    H=[g for g in L.symmetries if g[q]==q and {g[p] for p in E}==set(E)]
    out=[E]
    for v in E:
        if min(g[v] for g in H)==v:out.append(tuple(t for t in E if t!=v))
    return out
def req(mode,lo,hi):
    if mode=='first':
        for row in Path('candidate/weights.txt').read_text().splitlines():
            print(*(n for z in row.split()[:5] for n in (Q(z).numerator,Q(z).denominator)))
    else:
        print(10)
        for i,row in S.law().items():print(i,*(n for z in row for n in (z.numerator,z.denominator)))
        print(0,0,0,0)
    for j,pins in enumerate(tags()):
        if not lo<=j<hi:continue
        for z in [0,1]:
            p=dict.fromkeys(pins,1);p[q]=z
            if mode=='first':print(j,z,0,len(p),10)
            else:
                p[L.origin]=1;print(81,j,z,len(p))
            for x,v in sorted(p.items()):print(*x,v)
            if mode=='first':print(*L.fields)
def read(j):
    m={(i,z):(n,t) for i,h,z,n,t in (map(int,r.split()) for r in Path(f'proof/next{j}.txt').read_text().splitlines()) if h==j}
    a=[tuple(map(int,r.split())) for r in Path(f'proof/nother{j}.txt').read_text().splitlines()]
    assert len(a)==30 and len(m)==20
    assert {i:n for k,h,z,i,n in a if k==0}=={i:L.Z[i] for i in L.fields}
    assert { (i,z):n for k,h,z,i,n in a if k==81 and h==j}=={k:v for k,(n,v) in m.items()}
    assert all(0<t<n<L.Z[i] for (i,z),(n,t) in m.items())
    return m
def verify(which):
    for j,pins in enumerate(tags()):
        if j>=which:break
        print('event',j,'query',q,'occupations',pins)
        m=read(j)
        for r in [0,1,2]:
            def score(z):
                def num(v):
                    n,t=v;return (n-t,t,n)[r]
                u={i:Q(num(m[i,z]),L.Z[i]) for i in L.fields}
                return L.dot(L.d,u)/L.dot(L.w,u)
            x=score(0)-score(1)
            if j==0 and r==1:assert x<0
            if j>0:assert 0<=x<=1
            print('root',r,*L.bounds(x,32))
    print('PASS higher layer response and checked deletions',which)
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='verify':verify(int(sys.argv[2]))
    elif mode=='list':print(len(tags()),tags())
    else:req(mode,int(sys.argv[2]),int(sys.argv[2])+1)

