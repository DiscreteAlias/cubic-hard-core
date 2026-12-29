"""Independent count of support and legal comparison orbits for (1,2,8)."""
from itertools import combinations,permutations,product
from math import comb
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
assert __debug__
def norm(p):return sum(map(abs,p))
def dist(p,q):return sum(abs(x-y) for x,y in zip(p,q))
V=[v for v in product(range(-3,4),repeat=3) if 0<norm(v)<=3]+[(0,0,0)]
index=V.index
F,B,O=({i for i,v in enumerate(V) if norm(v)==n} for n in (1,2,3))
N=[{i for i,v in enumerate(V) if dist(v,q)==1} for q in V]
mov=[tuple(index(tuple(s[i]*v[p[i]] for i in range(3))) for v in V) for p in permutations(range(3)) for s in product((-1,1),repeat=3)]
unit=tuple(range(63))
assert len(set(mov))==48 and list(map(len,(F,B,O)))==[6,18,38]
def shape(i):return max(map(abs,V[i]))==2
def order(t):
    a,b,c=t
    return (-len(N[a]&{b,c}), -int(shape(b))-int(shape(c)), dist(V[b],V[c]),sorted([V[b],V[c]]))
def act(t,g):
    a,b,c=t
    return g[a],*sorted((g[b],g[c]))
def rep(t):return min(act(t,g) for g in mov)
types=sorted({rep((12,b,c)) for b,c in combinations(sorted(B),2)},key=order)
orbit={}
for k,t in enumerate(types):
    for g in mov:assert orbit.setdefault(act(t,g),k)==k
assert len(orbit)==6*comb(18,2)
def cycles(S,g):
    S=set(S)
    while S:
        q=min(S);C={q};S.remove(q)
        while (q:=g[q]) in S:C.add(q);S.remove(q)
        yield C
def sub(x):
    return (frozenset().union(*s) for n in range(len(x)+1) for s in combinations(x,n))
def free(i):return 1<<(i-1) if i else 0
def count(t,g):
    a,b,c=t
    assert act(t,g)==t
    D=list(cycles({b,c},g))
    # each nonempty orbit of pinned outer sites has the same neighbors among center cycles
    outer=[(len(Z),sum(1<<i for i,H in enumerate(D) if any(N[z]&H for z in Z))) for Z in cycles(O,g)]
    hits=sum(1<<i for i,H in enumerate(D) if H&N[a])
    base=defaultdict(int)
    base[0,0,0,0]=1
    # distribution by size, nonempty neighborhoods, isolated orbit count and singleton counts
    for r,m in outer:
        for (sz,h,i,j),n in list(base.items()):
            if sz+r<=8:base[sz+r,h|m,i+(not m),j+(r==1)]+=n
    z=Counter()
    for (sz,h,i,j),n in base.items():
        if sz!=8:continue
        iso=[u for u in range(len(D)) if not (h|hits)>>u&1]
        s=1+sum(len(H)==1 for H in D)+j
        j0=sum(len(H)==1 for u,H in enumerate(D) if u in iso)+int(not hits)
        # Track the isolated singleton outer cycles by recomputing with a marked variable below.
        z['sup']+=n
        z['edgeless']+=n*int(not (h|hits))
        z['clean3']+=n*2**(len(iso)+i)
    dp=defaultdict(int);dp[0,0,0,0,0]=1
    for r,m in outer:
        for (sz,h,i,j,l),n in list(dp.items()):
            if sz+r<=8:dp[sz+r,h|m,i+(not m),j+(r==1),l+(r==1 and not m)]+=n
    for (sz,h,i,j,l),n in dp.items():
        if sz!=8:continue
        iso=[u for u in range(len(D)) if not (h|hits)>>u&1]
        s=1+sum(len(H)==1 for H in D)+j
        s0=sum(len(H)==1 for u,H in enumerate(D) if u in iso)+int(not hits)+l
        i+=len(iso)+int(not hits)
        z['clean0']+=n*((s-s0)*2**i+s0*free(i))
    for d in range(1<<len(D)):
        one=sum(len(H)==1 for i,H in enumerate(D) if d>>i&1)
        # Sum free choices and number of occupied singleton cycles over each choice.
        p=[1]+[0]*8;v=[one]+[0]*8
        for r,m in outer:
            h=1+int(not d&m)
            for j in range(8,r-1,-1):
                v[j]+=h*v[j-r]+int(h==2 and r==1)*p[j-r]
                p[j]+=h*p[j-r]
        z['gross3']+=p[8]
        z['gross1']+=v[8]
        z['gross0']+=v[8]+(not d&hits)*(v[8]+p[8])
    z['gross2']=z['gross0'];z['clean2']=z['clean0'];z['clean1']=0
    for lab in ('gross','clean'):z[lab]=sum(z[lab+str(k)] for k in range(4))
    return z
def one(t):
    G=[g for g in mov if act(t,g)==t]
    arr={g:count(t,g) for g in G}
    assert arr[unit]['sup']==comb(38,8)
    n=48//len(G)
    a={};b={}
    for s in arr[unit]:
        p=sum(r[s] for r in arr.values())
        assert p%len(G)==0
        a[s]=p//len(G);b[s]=n*arr[unit][s]
    return n,a,b
def main():
    print('types',len(types),'labelled',len(orbit))
    z=defaultdict(Counter)
    for k,t in enumerate(types):
        a,b,c=t;adj=len({b,c}&N[a]);n,d,e=one(t)
        print('triple',k,*t,*map(V.__getitem__,t),'adj',adj,'images',n,'supports',d['sup'],'full',d['gross'],'unforced',d['clean'],'independent',d['edgeless'])
        for label,data in [('classes',d),('labels',e)]:
            print('detail',k,label,*[x for v in sorted(data.items()) for x in v])
            for h in (adj,3):z[h,label].update(data)
    for k,u in sorted(z.items()):
        print('total',*k,*[p for s in ['sup','gross','clean','edgeless'] for p in (s,u[s])])
    assert z[3,'labels']['sup']==918*comb(38,8)
if __name__=='__main__':main()
