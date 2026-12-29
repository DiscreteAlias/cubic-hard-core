"""Minimal identifying pins. Two transfers, the second one on observable events only."""
from itertools import product,combinations,permutations
from functools import lru_cache
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
import sys
import leaders as L
import second as S
assert __debug__
norm=L.distance
def layer(s):return frozenset(p for p in product(range(-s,s+1),repeat=3) if norm(p)==s)
W,G=layer(3),layer(4)
pre={q:frozenset(x for x in W if norm(x,q)==1) for q in G}
out={x:frozenset(q for q in G if x in pre[q]) for x in W}
def label(q):return tuple(sorted(map(abs,q),reverse=True))
def cubics(q):
    for p in permutations(range(3)):
        for s in product((1,-1),repeat=3):
            f=lambda v:tuple(v[p[i]]*s[i] for i in range(3))
            if f(q)==q:yield {x:f(x) for x in W}
def neighbors(x):
    for a in range(3):
        for b in [1,-1]:yield tuple(v+(b if i==a else 0) for i,v in enumerate(x))
@lru_cache(None)
def representatives():
    rows=[];W1=sorted(W)
    for q,n in [((2,1,1),2),((3,1,0),3),((2,2,0),3),((4,0,0),4)]:
        minimal={};indices={x:1<<j for j,x in enumerate(W1)}
        masks={h:sum(indices[t] for t in pre[h]) for h in G}
        for x in pre[q]:
            rem=out[x]-{q}
            assert len(rem)==5-sum(bool(t) for t in x)
            if not all(pre[h]-{x} for h in rem):continue
            assert len(rem)>=n
            if len(rem)!=n:continue
            for z in product(*(pre[h]-{x} for h in rem)):
                assert len(set(z))==n and not set(z)&pre[q]
                minimal.setdefault(tuple(sorted(z)),set()).add(x)
        assert minimal
        # Independent exhaustive enumeration of all occupied L3 patterns up to the optimum.
        sites=sorted(W-pre[q]);test={}
        for size in range(n+1):
            for a in combinations(sites,size):
                bits=sum(indices[t] for t in a)
                v={x for x in pre[q] if all(masks[h]&bits for h in out[x]-{q})}
                if v:test[a]=v
        assert test==minimal
        sym=list(cubics(q));nq=sum(label(t)==q for t in G)
        assert nq*len(sym)==48
        def orbit(t):return {tuple(sorted(g[x] for x in t)) for g in sym}
        reps=sorted({min(orbit(t)) for t in test})
        assert sum(len(orbit(t)) for t in reps)==len(test)
        for a in reps:
            x=min(test[a])
            rows.append((q,a,x,len(orbit(a))*nq))
    return rows
def geom():
    r=representatives()
    for i,(q,a,x,n) in enumerate(r):
        print(i,'query',q,'occupied',a,'private',x,'labels',n,'pins',len(a))
    print('PASS minimum identifying sets',len(r),'labels',sum(z[-1] for z in r))
def ask():
    for row in Path('candidate/weights.txt').read_text().splitlines():
        print(*(n for v in row.split()[:5] for n in (Q(v).numerator,Q(v).denominator)))
    for j,(q,a,x,n) in enumerate(representatives()):
        for b in (0,1):
            print(j,b,0,len(a)+1,len(L.fields))
            for t in a:print(*t,1)
            print(*q,b)
            print(*L.fields)
def project(j):
    q,a,x,n=representatives()[j]
    cand=[v for v in neighbors(x) if norm(v)==2 and all(norm(t,v)>1 for t in a)]
    yield tuple(sorted(a)),()
    for i in range(len(cand)+1):
        for U in combinations(cand,i):
            off=tuple(sorted({y for v in U for y in neighbors(v) if y!=x}))
            assert not set(off)&set(a) and set(off)<=set(L.W)
            yield tuple(sorted(a+(x,))),off
def canon(t):return min((tuple(sorted(g[x] for x in t[0])),tuple(sorted(g[x] for x in t[1]))) for g in L.symmetries)
@lru_cache(None)
def tasks():return sorted({canon(t) for j in range(len(representatives())) for t in project(j)})
def other():
    d=S.law();print(len(d))
    for i,row in d.items():print(i,*(n for v in row for n in (v.numerator,v.denominator)))
    print(0,0,0,0)
    for j,(on,off) in enumerate(tasks()):
        print(73,j,0,len(on)+len(off))
        for x in on:print(*x,1)
        for x in off:print(*x,0)
def verify():
    obs={};tot={}
    for line in Path('proof/ident-observed.txt').read_text().splitlines():
        k,j,b,i,n=map(int,line.split())
        assert b==0 and k in (0,73) and i in L.fields
        if k==0:tot[i]=n;continue
        assert j in range(len(tasks())) and (j,i) not in obs and n>0
        obs[j,i]=n
    assert tot=={i:L.Z[i] for i in L.fields} and len(obs)==10*len(tasks())
    raw={}
    for s in Path('proof/ident-direct.txt').read_text().splitlines():
        i,j,b,n,t=map(int,s.split())
        assert 0<t<n<L.Z[i] and i in L.fields and b in (0,1) and (i,j,b) not in raw
        raw[i,j,b]=n,t
    assert len(raw)==20*len(representatives())
    for j,(q,a,x,n) in enumerate(representatives()):
        p=[tasks().index(canon(w)) for w in project(j)]
        for i in L.fields:
            vacant=sum(obs[v,i] for v in p[1:])+obs[p[1],i]
            assert vacant==raw[i,j,0][0] and obs[p[0],i]-vacant==raw[i,j,1][0]
        for r in (2,0,1):
            def score(b):
                def value(i):
                    n,t=raw[i,j,b];return Q((n-t,t,n)[r],L.Z[i])
                u={i:value(i) for i in L.fields}
                return L.dot(L.d,u)/L.dot(L.w,u)
            y=score(1)-score(0)
            print('case',j,'shape',''.join(map(str,q)),'pins',len(a),'root',r,'response',*L.bounds(y,23),'test','negative' if y<0 else 'above' if y>1 else 'pass')
    print('PASS all free-root projected counts',len(raw),'observable events',len(tasks()))
if __name__=='__main__':globals()[sys.argv[1]]()
