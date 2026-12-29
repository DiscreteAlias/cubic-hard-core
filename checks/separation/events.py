"""Exact column generator for the projected comparisons. No numerical packages."""
from pathlib import Path
from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction as Q
from functools import lru_cache
from math import prod
import json
assert __debug__
base=Path(__file__).resolve().parent
I=tuple(range(9))+(37,)
def norm(t):return sum(map(abs,t))
def adjacent(v,t):return sum(abs(a-b) for a,b in zip(v,t))==1
def shape(v):return ''.join(map(str,sorted(map(abs,v),reverse=True)))
def layer(n):return frozenset(t for t in product(range(-n,n+1),repeat=3) if norm(t)==n)
X,A,B=map(layer,(3,4,5))
W=sorted(set().union(*(layer(k) for k in range(4))))
assert list(map(len,[X,A,B,W]))==[38,66,102,63]
pre={h:frozenset(t for t in X if adjacent(t,h)) for h in A}
post={h:frozenset(t for t in B if adjacent(t,h)) for h in A}
def vac(S):return frozenset().union(*(pre[h] for h in S))
def opened(V):return frozenset(h for h in A if pre[h]<=V)
def neighbors(S):return frozenset().union(*(post[h] for h in S))
shapes=['500','410','320','311','221']
raw=(base/'fields.txt').read_text().splitlines()
law={i:dict(zip(shapes,map(Q,raw[i].split()[:5]))) for i in I}
assert tuple(i for i,l in enumerate(raw) if Q(l.split()[5]))==I
def branch_counts():
    counts={}
    for line in (base/'bulk.txt').read_text().splitlines():
        t=line.split();i=int(t[0]);tag=t[1];b=int(t[2]);c=list(map(int,t[3:]))
        assert i in I and len(c)==64 and c[0]>0 and (tag,b,i) not in counts
        assert all(0<=m<=c[0] for m in c[1:])
        counts[tag,b,i]=c
    assert len(counts)==50
    return counts
cnt=branch_counts()
Z={i:cnt['all',-1,i][0] for i in I}
def occupied(x):return [Q(cnt['all',-1,i][1+W.index(x)],Z[i]) for i in I]
terminal_mass={i:Q(prod(law[i][shape(t)].numerator+law[i][shape(t)].denominator for t in B),Z[i]) for i in I}
# Exterior factor for the exact occupied set S on shell four, with every other gate vacant.
@lru_cache(None)
def factor(S):
    covered=neighbors(S)
    return tuple(terminal_mass[i]/prod(1+law[i][shape(y)] for y in covered) for i in I)
@lru_cache(None)
def summed(S,K):
    # Intentionally enumerate all subsets of the gates left free.
    assert not S&K
    r=[Q(0)]*10
    for d in range(len(K)+1):
        for T in combinations(K,d):
            r=[a+b for a,b in zip(r,factor(S|frozenset(T)))]
    return r
def gate(row):
    S=frozenset(map(tuple,row['switches']))
    K=frozenset(map(tuple,row['background']))
    q=tuple(row['query'])
    assert q in S and not S&K and S|K<=A
    assert len(S)==len(row['switches']) and len(K)==len(row['background'])
    # Full union opens exactly the required set. Each switch has a private contact.
    assert opened(vac(S|K))==S|K
    assert all(pre[h]-vac((S|K)-{h}) for h in S)
    assert opened(vac(K))==K
    return summed(S,K),summed(S-{q},K)
def cols(row):
    name=row['type']
    if name=='gate':return gate(row)
    if name=='free':
        t=tuple(row['query']);assert t in W and norm(t)==2
        x=occupied(t);return x,[1-y for y in x]
    assert name in ('A','T1')
    return [[Q(cnt[name,b,i][0],Z[i]) for i in I] for b in (0,1)]
def root():
    x=occupied((0,0,0));return x,[1-y for y in x]
edges=list(combinations(range(10),2))
pairs=list(combinations_with_replacement(range(10),2))
triples=list(combinations_with_replacement(range(10),3))
cycles=list(combinations(range(10),3))
def features(ab):
    a,b=ab
    assert min(a+b)>0
    # Only this common scale cancels. Each row uses its own scale.
    a=[x*10/sum(a) for x in a];b=[x*10/sum(b) for x in b]
    return ([a[i]*b[j]-a[j]*b[i] for i,j in edges],[(a[i]*b[j]+a[j]*b[i])/2 for i,j in pairs])
def directions(i,j,k):return [(k,edges.index((i,j)),1),(j,edges.index((i,k)),-1),(i,edges.index((j,k)),1)]
def read():return json.loads((base/'rows.json').read_text())

