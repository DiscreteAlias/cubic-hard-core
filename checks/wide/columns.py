"""Exact column generator for the projected comparisons. No numerical packages."""
from pathlib import Path
from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction as Q
from functools import lru_cache
from math import prod
import json
assert __debug__
base=Path(__file__).resolve().parent
I=tuple(range(51))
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
assert tuple(i for i,l in enumerate(raw) if Q(l.split()[5]))==tuple(range(9))+(37,)
def branch_counts():
    counts={}
    for line in (base/'counts.txt').read_text().splitlines():
        t=line.split();i=int(t[0]);tag=t[1];b=int(t[2]);c=list(map(int,t[3:]))
        assert i in I and len(c)==64 and c[0]>0 and (tag,b,i) not in counts
        assert all(0<=m<=c[0] for m in c[1:])
        counts[tag,b,i]=c
    assert len(counts)==51 and all((t,s)==("all",-1) for t,s,i in counts)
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
    r=[Q(0)]*51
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
    if row['type']=='gate':return gate(row)
    assert row['type']=='free' and tuple(row['query'])==(0,0,2)
    t=occupied((0,0,2));return t,[1-y for y in t]
def root():
    t=occupied((0,0,0));return t,[1-y for y in t]
def check():
    z={}
    for line in (base/'diag.txt').read_text().splitlines():
        j,u,v,i,n=map(int,line.split())
        assert j in range(3) and i in I and u==v==0 and (j,i) not in z
        z[j,i]=n
    assert len(z)==153
    for i in I:
        assert [z[j,i] for j in range(3)]==[Z[i]]+[cnt['all',-1,i][1+W.index(t)] for t in [(0,0,0),(0,0,2)]]
    print('PASS 153 exact integers from two transfers')
if __name__=='__main__':check()
