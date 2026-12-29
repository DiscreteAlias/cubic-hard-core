"""Exhaust all two by two by 29 placements on one unforced example using full marginals."""
from rays import C,L,S,Q,Path,sys,encode,named,TIPS
from sample import fields,ball,rows,norm,o
from joint import vscore
from jump import clean,goal,base,canon
assert __debug__
event=((-1,-1,-1),2,((0,0,3),(0,1,1),(3,0,0)),((-3,0,0),(0,-3,0),(0,-1,2),(0,0,-3),(0,2,0),(2,0,1),(2,1,0)))
q,r,on,off=event
a,b=sorted(v for v in on+off if norm(v)==2)
assert r==2 and a in on and b in off and len(on)+len(off)==10 and norm(q)==3 and clean(encode(event))
def cases():
    for j,s in enumerate((a,b)):
        for t in range(2):
            pins={q:t,**dict.fromkeys(set(on)-{s},1),**dict.fromkeys(set(off)-{s},0)}
            assert len(pins)==10
            yield j,t,pins
def request():
    for row in rows:print(*(n for v in row.split()[:5] for n in (Q(v).numerator,Q(v).denominator)))
    for j,t,pins in cases():
        print(j,t,1,len(pins),len(fields))
        for v,x in sorted(pins.items()):print(*v,x)
        print(*fields)
def data():
    vals={};pins={(j,t):p for j,t,p in cases()}
    for s in Path('proof/exchange.txt').read_text().splitlines():
        i,j,t,n,*w=map(int,s.split())
        assert i in fields and len(w)==63 and 0<n<=L.Z[i] and min(w)>=0 and max(w)<=n
        assert (i,j,t) not in vals
        x=dict(zip(ball,w));assert all(x[v]==n*y for v,y in pins[j,t].items())
        vals[i,j,t]=n,x
    assert len(vals)==4*len(fields)
    return vals
def analysis():
    d=data()
    def total(j,s,z):
        def count(i,t):
            n,w=d[i,j,t]
            return n if s is None else w[s] if z else n-w[s]
        return tuple(tuple(count(i,t) for i in fields) for t in (0,1))
    original=total(0,a,1);assert original==total(1,b,0)
    R=vscore(original);assert base<R<goal
    print('source',named(event),'labels',len(L.orbit(event)))
    print('score',*L.bounds(R,36))
    raw={event:original};results={}
    free=sorted(v for v in ball if norm(v)==3 and v not in (q,)+on+off)
    assert len(free)==29
    for j,s in enumerate((a,b)):
        print('deleting',s,*L.bounds(vscore(total(j,None,0)),24))
        for t in (0,1):
            pool={}
            for y in free:
                legal=not t or all(L.distance(y,x)>1 for x in (q,)+on if x!=s)
                v=total(j,y,t)
                assert all((n>0)==legal for vec in v for n in vec)
                if not legal:continue
                target=(q,r,tuple(sorted((set(on)-{s})|({y} if t else set()))),tuple(sorted((set(off)-{s})|({y} if not t else set()))))
                pool[y]=vscore(v)
                results[j,t,y]=pool[y],target
            best=max(pool.values());win=sorted(y for y,z in pool.items() if z==best)
            plus=sum(z>R for z in pool.values())
            print('release',s,'spin',t,'legal',len(pool),'improving',plus,'best',win,*L.bounds(best,30))
            for y in win:raw[results[j,t,y][1]]=total(j,y,t)
    best=max(x for x,k in results.values())
    winners=[(j,t,y) for (j,t,y),(x,k) in results.items() if x==best]
    assert R<best<goal
    print('legal',len(results),'attempted',4*len(free),'increasing',sum(x>R for x,k in results.values()))
    print('best',*L.bounds(best,36),'moves',winners)
    print('shortfall',*L.bounds(goal-best,36))
    print('gain',*L.bounds(best-R,36))
    return raw,best,winners
def reps():
    import contextlib,io
    with contextlib.redirect_stdout(io.StringIO()):raw,_,_=analysis()
    out=[]
    for key in raw:
        m,r,q,w=encode(key)
        out.append(S.rep(q,r,m,w))
    return out
def verify():
    raw,best,winners=analysis()
    items=[tuple(map(int,z.split())) for z in Path('proof/exchangesecond.txt').read_text().splitlines()]
    counts={(j,t,i):n for k,j,t,i,n in items if k==15}
    assert len(counts)==20*len(raw) and len(items)==len(counts)+10
    assert {i:n for k,j,t,i,n in items if k==0}=={i:L.Z[i] for i in fields}
    assert all(tuple(tuple(counts[j,t,i] for i in fields) for t in (0,1))==v for j,v in enumerate(raw.values()))
    print('PASS exact exchange and second counts',len(counts))
    return best,winners
if __name__=='__main__':
    if sys.argv[1]=='request':request()
    elif sys.argv[1]=='other':S.emit(15,lambda k:reps())
    elif sys.argv[1]=='verify':verify()
    else:analysis()
