"""Classify full and fresh leaders. Test all pre-filtered comparisons for each geometry."""
from fractions import Fraction as Q
from collections import Counter,defaultdict
from pathlib import Path
from functools import lru_cache
import leaders as L
import second as S
import census as C
import sys
assert __debug__
def cutoff(k):return float.fromhex(Path(f'proof/cut{k}.txt').read_text().strip())
def status(k,u):
    m,r,q,w=u
    fixed=(w&~(1<<q))|((r==1)<<62);blank=m^w
    for i in C.anchors(k):
        if blank>>i&1 and any(fixed>>j&1 for j in C.N[i]):return 'forced'
        if fixed>>i&1 and any(blank>>j&1 for j in C.N[i]):return 'forced'
    if m in C.relevant():return C.relevant()[m][1]
    if r==0 and q in C.O:
        a=C.anchors(k)[0]
        if all(m>>j&1 or any(i in C.O and fixed>>i&1 for i in C.N[j]) for j in C.N[a]&C.B):
            # A retained, strictly positive such row with a closed gate set needs separate credit.
            if open_contact(q,fixed):return 'isolated'
    return 'new'
def open_contact(q,fixed):
    for d in C.F:
        t=tuple(a+b for a,b in zip(C.V[q],C.V[d]))
        if C.norm(t)==4 and not any(fixed>>j&1 and C.dist(t,C.V[j])==1 for j in C.O):return True
    return False
@lru_cache(None)
def stream(k):
    floor=cutoff(k)
    rows=Path(f'proof/sweep{k}.log').read_text().splitlines()
    end=rows[-1].split()
    assert end[:3]==['completed',str(k),'0']
    trace=C.nums(end[4:])
    assert not any(trace[key] for key in ['pending','low','high','fail'])
    kept={r[7:] for r in rows if r.startswith('retain ')}
    seen={};hits=set()
    for s in Path(f'proof/near{k}.txt').open():
        s=s.rstrip();kept.discard(s)
        m,r,q,w,x,y=s.split()
        u=tuple(map(int,(m,r,q,w)))
        lo,hi=map(float.fromhex,(x,y))
        assert u not in seen and 0<lo<=hi<1 and hi>=floor
        hits.add(u[0])
        seen[u]=(lo,hi)
    assert len(hits)==trace['peaks'] and not kept
    return seen
@lru_cache(None)
def classes(k):
    floor=cutoff(k)
    items=stream(k)
    origins={u:status(k,u) for u in items}
    bounds=[max([floor]+[a for u,(a,b) in items.items() if not fresh or origins[u]=='new']) for fresh in (False,True)]
    bounds.append(max([floor]+[a for u,(a,b) in items.items() if origins[u]!='forced']))
    selected=defaultdict(list);source={}
    check=Q(99,100);near=defaultdict(list)
    for u,(a,b) in items.items():
        which=origins[u];bound=bounds[0 if which=='forced' else 1 if which=='new' else 2]
        if b<bound and b<.99:continue
        entry=L.decode(k,*u)
        key=min(L.orbit(entry));assert source.setdefault(key,which)==which
        v=(entry,Q(a),Q(b))
        if b>=bound:selected[key].append(v)
        if Q(b)>=check:near[key].append(v)
    for key,values in near.items():
        lo=max(a for _,a,b in values);hi=min(b for _,a,b in values)
        assert lo<=hi
        if lo<=check<=hi:selected[key]=values
    if bounds[0]>floor:
        y,=[r.split()[1] for r in Path(f'proof/sweep{k}.log').read_text().splitlines() if r.startswith('best_lower ')]
        assert float.fromhex(y)==bounds[0]
    return dict(sorted(selected.items())),source,Counter(origins.values()),list(map(Q,bounds)),near
@lru_cache(None)
def secondary(k):
    floor=cutoff(k)
    # Independent bit masks for forced vacancies and inherited support orbits.
    outer=C.mask(C.O);both=C.mask(C.anchors(k))
    old=set()
    ff=C.mask(C.F);bb=C.mask(C.B)
    for data in C.oldsets():
        for m in data:
            if (m&ff).bit_count()==1 and (m&bb).bit_count()==2:
                for h in S.mov:
                    if C.flip(m&~outer,h)==both:old.add(C.flip(m,h))
    nbr=[sum(1<<i for i,v in enumerate(S.V) if sum(abs(a-b) for a,b in zip(p,v))==1) for p in S.V]
    items=[];top=unforced=fresh=floor
    for (m,r,q,w),(l,h) in stream(k).items():
        on=(w&~(1<<q))|((r==1)<<62)
        blocked=0
        while on:
            v=on&-on;blocked|=nbr[v.bit_length()-1];on-=v
        new=not (blocked&(m^w)) and m not in old
        if new and r==0 and q in C.O:
            a=C.anchors(k)[0]
            cover=m
            for j in C.O:
                if on>>j&1:cover|=nbr[j]
            if not nbr[a]&C.mask(C.B)&~cover and open_contact(q,on):new=False
        assert new==(status(k,(m,r,q,w))=='new')
        kept=not (blocked&(m^w))
        assert kept==(status(k,(m,r,q,w))!='forced')
        if kept:unforced=max(unforced,l)
        if new:fresh=max(fresh,l)
        top=max(top,l);items.append((l,h,q,r,m,w,new,kept))
    answer=set();g=defaultdict(list)
    for l,h,q,r,m,w,new,kept in items:
        if h>=(fresh if new else unforced if kept else top):answer.add(S.rep(q,r,m,w))
        if h>=.99 and Q(h)>=Q(99,100):g[S.rep(q,r,m,w)].append((l,h))
    for key,v in g.items():
        if max(Q(l) for l,h in v)<=Q(99,100)<=min(Q(h) for l,h in v):answer.add(key)
    return sorted(answer)
def verify(k):
    floor=cutoff(k)
    data,source,bins,lower,near=classes(k)
    print('domain',k,'screened',sum(bins.values()),'sources',sorted(bins.items()),'exact cases',len(data))
    if not data:
        print('above .99 0 labels 0 by status []')
        assert not secondary(k) and lower[0]==Q(floor)
        print('all and new strictly below binary64',floor)
        return
    S.check(k,secondary)
    raw={}
    for line in Path(f'proof/counts{k}.txt').read_text().splitlines():
        i,j,b,n,t=map(int,line.split())
        assert i in L.fields and j in range(len(data)) and b in (0,1) and 0<=t<=n<=L.Z[i] and n>0
        q,r,on,off=list(data)[j]
        if r!=2:assert t==n*(r if r!=3 else b)
        if any(L.distance(v)==1 for v in on+((q,) if b else ())):assert t==0
        assert (i,j,b) not in raw
        raw[i,j,b]=Q(n,L.Z[i])
    assert len(raw)==20*len(data)
    values={}
    for j,(key,rows) in enumerate(data.items()):
        def score(b):
            v={i:raw[i,j,b] for i in L.fields}
            return L.dot(L.d,v)/L.dot(L.w,v)
        v=(-1)**L.distance(key[0])*(score(1)-score(0))
        assert 0<v<1 and all(l<=v<=h for _,l,h in rows)
        values[key]=v
        print('candidate',j,source[key],len(L.orbit(key)),*L.bounds(v,36))
    for i,name in enumerate(('full','new','unforced')):
        pool=[key for key in data if not i or source[key]=='new' or (i==2 and source[key]!='forced')]
        if not pool:
            assert lower[i]==Q(floor)
            print(name,'strictly below binary64',floor)
            continue
        best=max(values[key] for key in pool);assert best>=lower[i]
        win=[key for key in pool if values[key]==best]
        print(name,'maximum',*L.bounds(best,36),'classes',len(win),'labels',sum(len(L.orbit(key)) for key in win))
        for key in win:
            seen={v for v,l,h in data[key]}
            def supp(v):return {v[0],*v[2],*v[3]}-{L.origin}
            ref=supp(next(iter(seen)))
            assert {x for x in L.orbit(key) if supp(x)==ref}==seen
            q,r,on,off=key
            print(name,'winner',list(data).index(key),source[key],'query',q,'root',r,'occupied',on,'vacant',off)
        print(name,'discarded upper below',L.bounds(lower[i],21)[1])
    cut=Q(99,100)
    high=[]
    for key,rs in near.items():
        if key in values:
            assert values[key]!=cut
            if values[key]>cut:high.append(key)
        elif max(l for v,l,h in rs)>cut:high.append(key)
        else:assert min(h for v,l,h in rs)<cut
    print('above .99',len(high),'labels',sum(len(L.orbit(x)) for x in high),'by status',sorted(Counter(source[x] for x in high).items()))
    print('PASS exact extrema',k)
if __name__=='__main__':
    cmd=sys.argv[1];k=int(sys.argv[2])
    if cmd=='request':
        x=classes(k)[0]
        if x:L.request(k,(None,None,x))
    elif cmd=='other':
        y=secondary(k)
        if y:S.emit(k,lambda k:y)
    elif cmd=='verify':verify(k)
    else:raise AssertionError
