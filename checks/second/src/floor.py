"""Find the least attainable best score over unforced sources reaching 97/100."""
from jump import *
from sample import fields,ball,rows,norm,o
import exchange
assert __debug__
@lru_cache(None)
def select(k):
    # Determine additional marginal requests from this one sweep, without accessing other domains.
    out={}
    for u,(x,y) in P.stream(k).items():
        if Q(y)<base or not clean(u):continue
        if any(l>max(goal,Q(y)) for _,_,l,h in trials(u)):continue
        key=canon(u);out.setdefault(key,[]).append((Q(x),Q(y)))
    if k<=5:assert not out
    if k==6:assert list(out)==[exchange.event]
    return dict(sorted(out.items()))
def reduced(k):
    return k==12 and len(select(k))>4
@lru_cache(None)
def requested(k):
    if reduced(k) and Path(f'proof/extra{k}.txt').exists():
        import sparse
        return sparse.screen(k)[0]
    return select(k)
def holes(k):
    return sorted([(key,v) for key in requested(k) for v in key[2]+key[3] if norm(v)==2])
def cases(k):
    for j,(key,v) in enumerate(holes(k)):
        q,r,on,off=key
        for t in range(2):
            pins={q:t,**dict.fromkeys(set(on)-{v},1),**dict.fromkeys(set(off)-{v},0)}
            if r<2:pins[o]=r
            yield j,t,pins
def request(k):
    if not holes(k):return
    for row in rows:print(*(n for v in row.split()[:5] for n in (Q(v).numerator,Q(v).denominator)))
    for j,t,pins in cases(k):
        print(j,t,1,len(pins),len(fields))
        for v,x in sorted(pins.items()):print(*v,x)
        print(*fields)
def data(k):
    if not holes(k):return {}
    vals={};pins={(j,t):p for j,t,p in cases(k)}
    path=Path('proof/exchange.txt') if k==6 else Path(f'proof/marg{k}.txt')
    for s in path.read_text().splitlines():
        i,j,t,n,*w=map(int,s.split())
        assert i in fields and len(w)==63 and 0<n<=L.Z[i] and min(w)>=0 and max(w)<=n
        assert (i,j,t) not in vals
        x=dict(zip(ball,w));assert all(x[v]==n*y for v,y in pins[j,t].items())
        vals[i,j,t]=n,x
    assert len(vals)==len(pins)*len(fields)
    return vals
def exact(k):
    d=data(k)
    def recover(j,s,z):
        def value(i,t):
            n,w=d[i,j,t]
            return w[s] if z else n-w[s]
        return tuple(tuple(value(i,t) for i in fields) for t in (0,1))
    hlist=holes(k)
    out={}
    for a,(source,boxes) in enumerate(requested(k).items()):
        q,r,on,off=source
        results={};restore=None
        free=sorted(v for v in ball if norm(v)==3 and v not in (q,)+on+off)
        assert len(free)==29
        for j,(key,s) in enumerate(hlist):
            if source!=key:continue
            x=recover(j,s,s in on)
            if restore is None:restore=x
            assert restore==x
            for y in free:
                for t in (0,1):
                    occ=(q,)+tuple(set(on)-{s})
                    legal=not t or all(L.distance(y,v)>1 for v in occ)
                    pair=recover(j,y,t)
                    if not legal:
                        assert any(all(n==0 for n in vec) for vec in pair);continue
                    assert min(map(min,pair))>0
                    target=(q,r,tuple(sorted((set(on)-{s})|({y} if t else set()))),tuple(sorted((set(off)-{s})|({y} if not t else set()))))
                    y1=(-1)**(norm(q)+1)*vscore(pair)
                    assert 0<=y1<1
                    results[s,t,y]=y1,target,pair
        original=(-1)**(norm(q)+1)*vscore(restore)
        assert all(x<=original<=y for x,y in boxes) and original!=base
        best=max(x for x,_,_ in results.values())
        winners=[move for move,(x,t,p) in results.items() if x==best]
        print('tested',k,a,'legal',len(results),'improve',sum(x>original for x,t,p in results.values()),'score',*L.bounds(original,24),'best',*L.bounds(best,24),'moves',winners)
        if original>base:out[source]=original,restore,best,{m:results[m][1:] for m in winners}
    return out
def resolve(end,include_failures=False):
    g=pool(end)
    needed={canon(u) for u,(x,y,k,t) in g.items() if y>=base and not any(lo>max(goal,y) for _,_,lo,hi in t)}
    assert needed==set().union(*(set(select(k)) for k in range(4,end+1)))
    allx={};certs={}
    import sparse
    for k in range(4,end+1):
        more=exact(k)
        if k==10 or reduced(k):
            sparse.review(k)
            must,extras,n=sparse.screen(k)
            if k==10:
                assert set(more)==set(select(k))
                assert all(more[key][2]>=lb and lg<=more[key][2]-more[key][0]<=hg for key,(lb,lg,hg) in extras.items())
                src={int(z[0]):tuple(map(int,z[1:])) for z in map(str.split,Path('proof/extra10.txt').read_text().splitlines())}
                for key,(a,_,v,w) in more.items():
                    boxes,interval=sparse.reconstruct(key,src)
                    assert all(lo<=a<=hi for lo,hi in boxes) and interval[0]<=v<=interval[1]
                print('PASS sparse comparison against all exact perpendicular diagonal optima',len(more))
            else:
                assert set(more)<=set(must)
                certs.update(extras)
        allx.update(more)
    floor=min(v[2] for v in allx.values())
    assert floor<goal
    subset={k:v for k,v in allx.items() if v[2]==floor}
    print('supplementary sources',len(needed),'above 0.97',len(allx)+len(certs),'optima by marginal recount',len(allx))
    assert all(lb>floor and (lg>0 or hg<0) for lb,lg,hg in certs.values())
    print('least best',*L.bounds(floor,36),'orbits',len(subset),'labels',sum(len(L.orbit(key)) for key in subset))
    non={key for key,v in allx.items() if v[2]<=v[0]}|{k for k,v in certs.items() if v[2]<0}
    strict=not non
    print('all unforced above 0.97 can improve',strict)
    out={}
    for key,(orig,pair,best,moves) in sorted(subset.items()):
        print('limiting case',named(key),'response',*L.bounds(orig,36),'gain',*L.bounds(best-orig,36))
        out[key]=pair
        for move,(target,data) in sorted(moves.items()):
            print('attaining move',move,'target',named(target))
            out[target]=data
    gap=min(v[2]-v[0] for v in allx.values())
    proven=min(max(z[2] for z in t)-h for u,(x,h,k,t) in g.items() if h>=base and any(z[2]>max(h,goal) for z in t))
    assert proven>0 and all(lg>gap for lb,lg,hg in certs.values())
    print('lower bound on gain for sources with proven jumps',L.bounds(proven,24)[0])
    fresh={canon(u) for u,(x,y,k,t) in g.items() if y>=base and P.status(k,u)=='new'}
    rest=non.intersection(fresh)
    print('nonimproving',len(non),'labels',sum(len(L.orbit(key)) for key in non),'new',len(rest),'labels',sum(len(L.orbit(key)) for key in rest),'ties',sum(v[2]==v[0] for v in allx.values()))
    if gap<proven:
        worst={k:v for k,v in allx.items() if v[2]-v[0]==gap}
        print('least gain',*L.bounds(gap,36),'orbits',len(worst),'labels',sum(len(L.orbit(key)) for key in worst))
        for key,(orig,pair,best,moves) in sorted(worst.items()):
            print('least gain source',named(key),'response',*L.bounds(orig,36),'optimum',*L.bounds(best,36))
            out[key]=pair
            for move,(target,data) in sorted(moves.items()):
                print('least gain move',move,'target',named(target))
                out[target]=data
    else:
        print('lower bound on gain in all cases',L.bounds(proven,24)[0])
    if include_failures:return non,rest
    return out
def reps(end):
    import contextlib,io
    with contextlib.redirect_stdout(io.StringIO()):raw=resolve(end)
    out=[]
    for key in raw:
        m,r,q,w=encode(key)
        out.append(S.rep(q,r,m,w))
    return out
def verify(end):
    raw=resolve(end)
    items=[tuple(map(int,z.split())) for z in Path('proof/floorsecond.txt').read_text().splitlines()]
    counts={(j,t,i):n for k,j,t,i,n in items if k==16}
    assert len(counts)==20*len(raw) and len(items)==len(counts)+10
    assert {i:n for k,j,t,i,n in items if k==0}=={i:L.Z[i] for i in fields}
    assert all(tuple(tuple(counts[j,t,i] for i in fields) for t in (0,1))==v for j,v in enumerate(raw.values()))
    print('PASS extreme targets from both counts',len(counts))
if __name__=='__main__':
    cmd=sys.argv[1];k=int(sys.argv[2])
    if cmd=='request':request(k)
    elif cmd=='other':S.emit(16,lambda _:reps(k))
    elif cmd=='verify':verify(k)
    elif cmd=='domain':exact(k)
    elif cmd=='test':resolve(k)
    else:raise ValueError()
