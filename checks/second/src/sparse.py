"""Optional additional enclosure pass on replacement optima before the marginal recount."""
from rays import C,L,Q,B,O,Path,pts,encode,sys,lru_cache
assert __debug__
goal=Q(97,100)
nil=(0,0,0,0)
def add(v,w):return v[0]+w[0],v[1]+w[1],v[2]+w[2],v[3]+w[3]
def sub(v,w):return v[0]-w[1],v[1]-w[0],v[2]-w[3],v[3]-w[2]
def ratio(v):
    lo,hi,x,y=v
    assert 0<lo<=hi and x<=y
    return Q(x,hi if x>0 else lo),Q(y,lo if y>0 else hi)
def score(x,y):
    a,b=ratio(x);c,d=ratio(y)
    return a-d,b-c
def patterns(key):
    m,r,q,w=encode(key)
    assert q in C.O and r==2 and w>>q&1 and w.bit_count()>=3
    for a in pts(m&B):
        on=w&~(1<<a)&~(1<<q)
        free=m&~(1<<a)&~on
        assert on and free>>q&1
        for v in (0,1):
            u=on|(v<<q);f=free&~(v<<q)
            yield a,v,u,f,m
N={j:C.mask(C.N[j]) for j in C.B}
def legal(m):
    for i in pts(m&B):
        if N[i]&m:return False
    return True
def destinations(m,a):
    return [0,1<<a]+[1<<t for t in pts(O&~m)]
def subsets(on,avail):
    s=avail
    while True:
        yield (on|s,s.bit_count()&1)
        if s==0:return
        s=(s-1)&avail
def need(keys):
    todo=set()
    for key in keys:
        for a,v,u,f,m in patterns(key):
            if v:continue
            choices=destinations(m,a)
            for x,_ in subsets(u,f):
                for d in choices:todo.add(x|d)
    return {m for m in todo if legal(m)}
def reconstruct(key,values):
    src={};intervals={}
    for a,v,u,f,m in patterns(key):
        row={}
        for d in destinations(m,a):
            acc=nil
            for x,minus in subsets(u,f):
                val=values.get(x|d,nil)
                acc=sub(acc,val) if minus else add(acc,val)
            assert bool(acc[1])==legal(u|d)
            row[d]=acc
        for d in row:
            if not d:continue
            for spin in (0,1):
                p=row[d] if spin else sub(row[0],row[d])
                if d==1<<a:
                    if spin==(int(C.V[a] in key[2])):src[a,v]=p
                else:intervals[a,d,spin,v]=p
    original=[];scores=[]
    for a,v in src:
        if v:continue
        original.append(score(src[a,0],src[a,1]))
    for (a,d,spin,v),x in intervals.items():
        if v:continue
        y=intervals[a,d,spin,1]
        if x[1] and y[1]:scores.append(score(x,y))
    return original,(max(x[0] for x in scores),max(x[1] for x in scores))
@lru_cache(None)
def screen(k):
    from floor import select
    cases=select(k)
    required=need(cases);raw={}
    with Path(f'proof/extra{k}.txt').open() as f:
        for s in f:
            m,p,b,x,y=map(int,s.split());required.remove(m)
            assert 0<p<=b and x<=y and max(abs(x),abs(y),b)<44*10**14
            raw[m]=(p,b,x,y)
    assert not required
    out={}
    for key,boxes in cases.items():
        orig,(a,b)=reconstruct(key,raw)
        u=max(v[0] for v in orig+boxes);w=min(v[1] for v in orig+boxes)
        assert u<=w and a<=b
        out[key]=u,w,a,b
    if not any(u>goal for u,w,a,b in out.values()):return cases,{},len(raw)
    t=min(b for u,w,a,b in out.values() if u>goal)
    g=min(b-u for u,w,a,b in out.values() if u>goal)
    require={};omit={}
    for key,(u,w,a,b) in out.items():
        if u<=goal or a<=t or a-w<=g or a<=w and b>=u:require[key]=cases[key]
        else:omit[key]=a,a-w,b-u
    assert require and len(require)+len(omit)==len(out)
    return require,omit,len(raw)
def review(k):
    keys,omit,n=screen(k)
    print('sparse transfer',k,'moments',n,'retained',len(keys),'omitted',len(omit))
    for label,h in [('target',0),('gain',1)]:
        if omit:print('discarded lower',label,*L.bounds(min(v[h] for v in omit.values()),24))
    assert all(v[1]>0 or v[2]<0 for v in omit.values())
    print('discarded strict failures',sum(v[2]<0 for v in omit.values()))
    print('PASS additional enclosures',k)
if __name__=='__main__':
    import floor
    k=int(sys.argv[2])
    if sys.argv[1]=='emit':
        for d in sorted(need(floor.select(k))):print(d)
    else:review(k)
