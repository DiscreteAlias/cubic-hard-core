"""Can a single change of support put an unforced comparison above 49/50?"""
import sys
from rays import C,L,S,Q,Path,Counter,defaultdict,pts,decode,encode,stripped,named,template,TIPS, B,O, lru_cache
import peaks as P
from joint import vscore
assert __debug__
goal=Q(49,50);base=Q(97,100)
@lru_cache(None)
def bank():
    d={}
    for k,b in ((2,3),(3,8)):
        group=[h for h in C.mov if h[b]==b]
        t=Path('../one/proof/sweep%d.log'%k).read_text().splitlines()
        assert t[-1].split()[:3]==['completed',str(k),'0']
        data=C.nums(t[-1].split()[4:])
        assert all(data[a]==0 for a in ('pending','fail','low','high'))
        lines=Path('../one/proof/near%d.txt'%k).read_text().splitlines()
        assert data['peaks']==len(set(z.split()[0] for z in lines))
        assert {z[7:] for z in t if z.startswith('retain ')}<=set(lines)
        for line in lines:
            m,r,q,w,l,h=line.split()
            m,r,q,w=map(int,(m,r,q,w));a,b1=map(Q,map(float.fromhex,(l,h)))
            assert 0<a<=b1<1 and b1>=Q(.98) and Q(.98)<goal
            assert m&~O==1<<b and m.bit_count()==11 and not w&~m
            assert r==2 and q in C.O and w>>q&1
            for g in group:
                key=(C.flip(m,g),r,g[q],C.flip(w,g))
                x,y=d.get(key,(0,1));assert max(a,x)<=min(b1,y)
                d[key]=max(a,x),min(b1,y)
    return d
@lru_cache(None)
def maps(b):return next(g for g in C.mov if g[b]==(3 if C.shape(b)==2 else 8))
def trials(u):
    m,r,q,w=u;d=bank()
    if r!=2 or q not in C.O:return
    for a,b in (tuple(pts(m&B)),tuple(pts(m&B))[::-1]):
        g=maps(b)
        m2=C.flip(m^(1<<a),g);w2=C.flip(w&~(1<<a),g)
        for i in pts(O&~m):
            for bit in (1,0):
                t=(m2|1<<g[i],r,g[q],w2|bit<<g[i])
                if t in d:
                    l,h=d[t]
                    if h<goal:continue
                    assert not bit or not (w>>b&1 and b in C.N[i])
                    assert not (w>>b&1 and q in C.N[b])
                    yield (a,i,bit),t,l,h
def clean(u):
    m,r,q,w=u
    forced=0
    for a in pts(w&~(1<<q)|((r==1)<<62)):forced|=C.mask(C.N[a])
    return not forced&(m^w)
@lru_cache(None)
def pool(end):
    d={};tags={}
    for k in range(4,end+1):
        for u,(a,b) in P.stream(k).items():
            if b<.96 or not clean(u):continue
            assert {i for i in pts(u[0]&B)}==set(C.anchors(k))
            m,r,q,w=u
            # Only images on this support need coalescing in this part of the proof.
            sym=[g for g in C.mov if {g[i] for i in C.anchors(k)}==set(C.anchors(k)) and C.flip(m,g)==m]
            key=min((m,r,g[q],C.flip(w,g)) for g in sym)
            x,y=d.get(key,(0,1))
            assert max(a,x)<=min(b,y)
            d[key]=max(a,x),min(b,y)
            tags[key]=k
    return {u:(Q(a),Q(b),tags[u],tuple(trials(u))) for u,(a,b) in d.items()}
def tip(u,item):
    (a,i,bit),t,l,h=item
    return bit and i in TIPS and not u[3]>>a&1
def simple(u,item):return tip(u,item) and clean(item[1])
def openchoice(u,item):return True
def occupy(u,item):return item[0][2] and not u[3]>>item[0][0]&1
def vacancy(u,item):return not item[0][2] and not u[3]>>item[0][0]&1
options={'any':openchoice,'unforced target':lambda u,z:clean(z[1]),'occupy':occupy,'vacancy':vacancy,'tip':tip,'clean tip':simple}
def pilot(end):
    g=pool(end)
    print('bank',len(bank()),'unforced records',len(g))
    for k in range(4,end+1):
        f={u:D for u,D in g.items() if D[2]==k}
        h=[u for u,(x,y,i,t) in f.items() if y>=base]
        print('group',k,len(f),'possible97',len(h),'border',sum(x<=base<=y for x,y,i,t in f.values()),'upper',float(max([0]+[D[1] for D in f.values()])))
    for label,pred in options.items():
        bad={u:(x,y,k) for u,(x,y,k,t) in g.items() if not any(l>goal and pred(u,item) for item in t for l in [item[2]])}
        hard={u:(x,y,k) for u,(x,y,k,t) in g.items() if not any(pred(u,item) for item in t)}
        if not bad:print(label,'all success');continue
        bound=max([Q(.96)]+[D[0] for D in hard.values()])
        maybe=[u for u,(x,y,k) in bad.items() if y>=bound]
        print(label,'lack',len(bad),'possible failure at 97',sum(y>=base for x,y,k in bad.values()),'definite failure at 97',sum(x>base for x,y,k in hard.values()),'maximum',float(bound),float(max(y for x,y,k in bad.values())),'leaders',len(maybe),'unresolved',len(set(maybe)-set(hard)))
        if label=='any' and maybe:print('example',decode(max(maybe,key=lambda u:bad[u][1])))
def extend(u,item):
    (a,i,bit),t,l,h=item
    b,=pts((u[0]&B)^(1<<a))
    return tip(u,item) and not u[3]&B and b in C.N[i]
options['extend']=extend

def outer(u):return u[2] in C.O
def every(u):return True
profiles=[('any',every,openchoice),('outer query',outer,openchoice),
    ('axial extension',every,extend),('axial extension with outer query',outer,extend),
    ('any occupied tip',every,tip),('vacancy',every,vacancy),
    ('unforced target',every,lambda u,z:clean(z[1]))]
@lru_cache(None)
def canon(u):return min(L.orbit(decode(u)))
def shape(u):
    m,r,q,w=u
    return (r,C.norm(C.V[q]),tuple(sorted(C.norm(C.V[i]) for i in pts(w&~(1<<q)))),tuple(sorted(C.norm(C.V[i]) for i in pts((m^w)&B))))
@lru_cache(None)
def prepare(end):
    g=pool(end);requests=defaultdict(list);cases={}

    def select(u,lo,hi):requests[canon(u)].append((lo,hi))
    for u,(l,h,k,t) in g.items():
        if l<=base<=h or l<=goal<=h:select(u,l,h)
        if h>=goal:
            for move,v,a,b in t:
                if b>=l and a<=h:
                    select(u,l,h);select(v,a,b)
    for label,predicate,allow in profiles:
        rows={u:[z for z in g[u][3] if allow(u,z)] for u in g if predicate(u)}
        sure={u for u,t in rows.items() if not t}
        bound=max([Q(.96)]+[g[u][0] for u in sure])
        remain=[]
        for u,t in rows.items():
            if any(i[2]>goal for i in t):continue
            l,h,k,_=g[u]
            if h>=bound:
                select(u,l,h);remain.append(u)
            if h>=base or h>=bound:
                for move,target,x,y in t:select(target,x,y)
        cases[label]=(rows,bound,remain)
    return dict(sorted(requests.items())),cases
def alt(end):
    out=[]
    for key in prepare(end)[0]:
        m,r,q,w=encode(key);assert decode((m,r,q,w))==key
        out.append(S.rep(q,r,m,w))
    assert len(set(out))==len(out)
    return out
def verify(end):
    g=pool(end);req,cases=prepare(end)
    print('source class intervals including threshold overlaps',len(g),'one-interior intervals after stabilizer',len(bank()))
    S.check(14,lambda _:alt(end),'jump')
    raw={}
    for line in Path('proof/jumpcounts14.txt').read_text().splitlines():
        i,j,b,n,t=map(int,line.split())
        assert i in L.fields and j in range(len(req)) and b in (0,1) and 0<=t<=n<=L.Z[i] and n>0
        assert (j,b,i) not in raw
        raw[j,b,i]=n
    other={(j,b,i):n for t,j,b,i,n in (map(int,s.split()) for s in Path('proof/jumpsecond14.txt').read_text().splitlines()) if t==14}
    assert raw==other
    values={}
    for j,(key,boxes) in enumerate(req.items()):
        pair=tuple(tuple(raw[j,b,i] for i in L.fields) for b in (0,1))
        y=(-1)**(1+L.distance(key[0]))*vscore(pair)
        assert all(l<=y<=h for l,h in boxes) and y not in (base,goal)
        values[key]=y
        print('jump candidate',j,*L.bounds(y,36),named(key))
    def reaches(u):
        l,h,k,t=g[u]
        if h<base:return False
        if l>base:return True
        return values[canon(u)]>base
    def wins(t):
        if any(x>goal for move,v,x,y in t):return True
        return any(values[canon(v)]>goal for move,v,x,y in t)
    source={u for u in g if reaches(u)}
    assert len({canon(u) for u in source})==len(source)
    def size(s):return (len(s),sum(len(L.orbit(decode(u))) for u in s))
    print('above 0.97 unforced classes and labels',*size(source),'shapes',sorted(Counter(shape(u) for u in source).items()))
    for k in range(4,end+1):
        a=[u for u in source if g[u][2]==k]
        print('domain',k,'above 0.97',*size(a),'new',*size([u for u in a if P.status(k,u)=='new']))
    high=set();bad=set();neutral=set()
    for u in source:
        x,y,k,t=g[u]
        if y<goal or (x<=goal and values[canon(u)]<goal):continue
        high.add(u)
        compare=[]
        for move,v,a,b in t:
            if b<x:compare.append(-1)
            elif a>y:compare.append(1)
            else:compare.append((values[canon(v)]>values[canon(u)])-(values[canon(v)]<values[canon(u)]))
        if 1 not in compare:
            bad.add(u)
            if 0 in compare:neutral.add(u)
    for label,subset in [('all',high),('cannot improve',bad),('tie possible',neutral)]:
        print('source above 0.98',label,*size(subset),'new',*size([u for u in subset if P.status(g[u][2],u)=='new']))
    for u in sorted(high):
        print('source98',g[u][2],P.status(g[u][2],u),'improve',u not in bad,'tie as best',u in neutral,named(canon(u)))
    for label,(rows,bound,remain) in cases.items():
        failures=[u for u in remain if not wins(rows[u])]
        pool97=source.intersection(rows)
        fail97={u for u in pool97 if not wins(rows[u])}
        print(label,'above 0.97 failed',*size(fail97),'out of',*size(pool97))
        if not failures:
            assert bound==Q(.96)
            print(label,'no failure at 0.96')
            continue
        best=max(values[canon(u)] for u in failures)
        assert best>=bound
        winners=[u for u in failures if values[canon(u)]==best]
        print(label,'largest failure',*L.bounds(best,36),'classes and labels',*size(winners),'candidates',sorted(list(req).index(canon(u)) for u in winners))
        print(label,'discarded edge below',L.bounds(bound,24)[1])
        assert bool(fail97)==(best>base)
    print('PASS outward jump and sharp cutoffs through',end)
if __name__=='__main__':
    cmd=sys.argv[1];end=int(sys.argv[2])
    if cmd=='overview':pilot(end)
    elif cmd=='request':L.request(14,(None,None,prepare(end)[0]))
    elif cmd=='other':S.emit(14,lambda _:alt(end))
    elif cmd=='verify':verify(end)
    else:raise AssertionError

