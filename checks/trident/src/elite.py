"""Direct integer test of every second-site release at the seven highest unforced classes."""
from threshold import *
from rule import cover
from functools import lru_cache
def sources():
    out={}
    for u,(l,h) in possible(10).items():
        if not direct(u):continue
        assert l>Q(1959,2000) or h<Q(1959,2000)
        if l>Q(1959,2000):
            key=canon(u);assert key not in out
            out[key]=l,h
    assert len(out)==7
    return dict(sorted(out.items()))
def blocks():
    for j,(q,r,on,off) in enumerate(sources()):
        assert r==2 and L.distance(q)==3 and all(L.distance(t)==3 for t in on)
        b,=[t for t in off if L.distance(t)==2]
        for bit in range(2):
            pins={**dict.fromkeys(on,1),**dict.fromkeys((t for t in off if t!=b),0),q:bit}
            assert len(pins)==10
            yield j,bit,pins,b
def request():
    for row in Path('candidate/weights.txt').read_text().splitlines():
        print(*(n for v in row.split()[:5] for n in (Q(v).numerator,Q(v).denominator)))
    for j,bit,pins,b in blocks():
        print(j,bit,1,len(pins),len(L.fields))
        for t,x in sorted(pins.items()):print(*t,x)
        print(*L.fields)
def second(k):
    out=[]
    for key in sources():
        m,r,q,w=encode(key)
        out.append(S.rep(q,r,m,w))
    return out
def readall():
    spec={(j,bit):(pins,b) for j,bit,pins,b in blocks()}
    tot={};marg={}
    for t in Path('proof/elite.txt').read_text().splitlines():
        i,j,bit,z,*v=map(int,t.split())
        assert 0<z<L.Z[i] and i in L.fields and len(v)==63 and (j,bit) in spec and (j,bit,i) not in tot
        tot[j,bit,i]=z
        pins,b=spec[j,bit]
        for x,n in zip(L.window,v,strict=True):
            assert 0<=n<=z
            if x in pins:assert n==z*pins[x]
            marg[j,bit,i,x]=n
    assert len(tot)==140
    return tot,marg
def calculate():
    tot,marg=readall()
    for j,bit,pins,b in blocks():
        for i in L.fields:print(j,bit,i,tot[j,bit,i]-marg[j,bit,i,b])
def verify():
    from contextlib import redirect_stdout
    from io import StringIO
    with redirect_stdout(StringIO()) as f:calculate()
    assert f.getvalue()==Path('proof/elitevectors.txt').read_text()
    raw={(j,bit,i):z for j,bit,i,z in (map(int,r.split()) for r in f.getvalue().splitlines())}
    alt=[tuple(map(int,s.split())) for s in Path('proof/elitesecond.txt').read_text().splitlines()]
    assert len(alt)==150
    assert {i:n for k,j,bit,i,n in alt if k==0}=={i:L.Z[i] for i in L.fields}
    assert raw=={(j,bit,i):n for k,j,bit,i,n in alt if k==23}
    tot,marg=readall();allframes=[];levels=[];winning=[]
    labels=0
    for j,key in enumerate(sources()):
        q,r,on,off=key;labels+=len(L.orbit(key))
        b,=[t for t in off if L.distance(t)==2]
        def score(t,z):
            data=tuple(tuple(marg[j,h,i,t] if z else tot[j,h,i]-marg[j,h,i,t] for i in L.fields) for h in (0,1))
            assert min(min(a) for a in data)>0
            return vscore(data)
        v=score(b,0)
        lo,hi=sources()[key]
        assert lo<=v<=hi
        u=encode(key)
        frames=[g for g in C.mov if C.V[g[u[2]]]==tuple(sorted(map(abs,q),reverse=True))]
        dest=[C.V[i] for i in sorted(C.O) if not u[0]>>i&1]
        assert len(dest)==30 and frames
        target={(C.index(t),bit):score(t,bit) for t in dest for bit in (0,1)}
        assert all(0<=x<=1 and x!=v for x in target.values())
        positive={p:x-v for p,x in target.items() if x>v}
        assert positive
        screened={}
        for (a,i,z),t,l,h in propose(u):
            if a!=C.index(b):continue
            assert l<=target[i,z]<=h
            screened[i,z]=l,h
        assert positive.keys()<=screened.keys()
        for g in frames:allframes.append({(g[i],bit):d for (i,bit),d in positive.items()})
        levels.append(v);winning.append((v,len(positive),len([1 for i,z in positive if z])))
        print('class',j,*L.bounds(v,36),'labels',len(L.orbit(key)),'wins',len(positive),'by occupation',sum(z for i,z in positive),'best',*L.bounds(max(target.values()),24),'event',key)
    print('classes',len(levels),'labels',labels,'frames',len(allframes),'proposals',len(levels)*60,'improvements',sum(t[1] for t in winning),'by occupation',sum(t[2] for t in winning))
    for z in ('either','vacant'):
        families=[frozenset(i for i,b in d if not b or z=='either') for d in allframes]
        sets=cover(families)
        if not sets:print(z,'no common list');continue
        # Independently enumerate every smaller set and all optima.
        from itertools import combinations
        n=len(sets[0]);assert n<=5
        for t in range(n+1):
            ans=[x for x in combinations(sorted(C.O),t) if all(not a.isdisjoint(x) for a in families)]
            assert ans==([] if t<n else sets)
        def gain(S):
            return min(max(x for (i,bit),x in d.items() if i in S and (not bit or z=='either')) for d in allframes)
        best=max(map(gain,sets))
        winners=[s for s in sets if gain(s)==best]
        print(z,'minimum',n,'solutions',len(sets),'best minimum gain',*L.bounds(best,30),'achievers',len(winners),'example',tuple(C.V[t] for t in winners[0]))
    print('PASS seven classes and all 420 trials')
if __name__=='__main__':
    op=sys.argv[1]
    if op=='other':S.emit(23,second)
    else:{'request':request,'calculate':calculate,'verify':verify}[op]()
