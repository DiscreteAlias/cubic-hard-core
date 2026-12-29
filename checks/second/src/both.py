"""Two simultaneous moves from the strict obstruction. Use all vacant and occupied destinations."""
from itertools import combinations,product
from functools import lru_cache
import stuck as B
from rays import L,C,Path,sys,Q,S
from sparse import score,sub
from joint import vscore
assert __debug__
q=C.index(B.q)
on=C.mask(map(C.index,B.on))&C.mask(C.O)
off=C.mask(map(C.index,B.off))&C.mask(C.O)
avail=sorted(u for u in C.O if not (off|on|1<<q)>>u&1)
assert len(avail)==29 and off.bit_count()==6 and on.bit_count()==2
def small(m):
    t=m
    while True:
        yield t
        if t==0:return
        t=(t-1)&m
def request():
    for n in range(3):
        for dest in combinations(avail,n):
            for t in small(off|1<<q):
                yield on|C.mask(dest)|t
@lru_cache(None)
def study():
    rows=Path('proof/both.txt').read_text().splitlines()
    boxes={int(i):tuple(map(int,a)) for i,*a in map(str.split,rows)}
    assert set(boxes)==set(request()) and len(boxes)==len(rows)==436*128
    assert all(len(x)==4 and 0<x[0]<=x[1] and x[2]<=x[3] and max(map(abs,x))<44*10**14 for x in boxes.values())
    @lru_cache(None)
    def base(m,b):
        s=(0,0,0,0)
        for v in small(off):
            z=boxes[on|m|v|(1<<q)]
            if not b:z=sub(boxes[on|m|v],z)
            if v.bit_count()&1:s=sub(s,z)
            else:s=tuple(x+y for x,y in zip(s,z))
        return s
    def lookup(H,V,b):
        x=C.mask(H);s=(0,0,0,0)
        for u in small(C.mask(V)):
            val=base(x|u,b)
            if u.bit_count()&1:s=sub(s,val)
            else:s=tuple(l+r for l,r in zip(s,val))
        return s
    proj={}
    for x,y in combinations(avail,2):
        for i,j in product(range(2),repeat=2):
            H=tuple(u for u,t in ((x,i),(y,j)) if t)
            V=tuple(u for u,t in ((x,i),(y,j)) if not t)
            p=score(lookup(H,V,0),lookup(H,V,1))
            assert 0<p[0]<=p[1]<1
            proj[H,V]=p
    assert len(proj)==4*406
    return proj
def value():
    import contextlib,io
    with contextlib.redirect_stdout(io.StringIO()):raw,_,_=B.analysis()
    return vscore(raw[B.event])
@lru_cache(None)
def choose():
    start=value();raw=study();out=set()
    for count in range(3):
        z={k:p for k,p in raw.items() if len(k[0])==count}
        cut=max(x for x,y in z.values())
        out.update(k for k,(x,y) in z.items() if y>=cut or x<=start<=y)
    return sorted(out)
def key(k):
    H,V=k
    return B.q,2,tuple(sorted([C.V[i] for i in C.O if on>>i&1]+[C.V[i] for i in H])),tuple(sorted([C.V[i] for i in C.O if off>>i&1]+[C.V[i] for i in V]))
def alt(k):
    H,V=k;m=on|off|(1<<q)|C.mask(H+V);w=on|(1<<q)|C.mask(H)
    return S.rep(q,2,m,w)
def inspect():
    start=value();raw=study()
    print('scores',len(raw),'above',sum(l>start for l,h in raw.values()),'ambiguous',sum(l<=start<=h for l,h in raw.values()),'exact candidates',len(choose()))
    for n in range(3):
        z=[(x,y,k) for k,(x,y) in raw.items() if len(k[0])==n]
        print('spin count',n,'choices',len(z),'improve',sum(x>start for x,y,k in z),'max',float(max(z)[0]),float(max(y for x,y,k in z)),max(z)[2])
def verify():
    inspect()
    raw=study();start=value()
    seq=choose()
    occ={}
    for s in Path('proof/bothcounts.txt').read_text().splitlines():
        i,j,t,n,o=map(int,s.split())
        assert i in L.fields and 0<=j<len(seq) and t in (0,1) and 0<=o<=n<=L.Z[i] and n>0 and (j,t,i) not in occ
        occ[j,t,i]=n
    secondary=[tuple(map(int,x.split())) for x in Path('proof/bothsecond.txt').read_text().splitlines()]
    assert len(occ)==20*len(seq)==len(secondary)-10
    assert occ=={(j,t,i):n for k,j,t,i,n in secondary if k==18}
    assert {i:n for k,j,t,i,n in secondary if k==0}=={i:L.Z[i] for i in L.fields}
    for j,k in enumerate(seq):
        v=vscore(tuple(tuple(occ[j,t,i] for i in L.fields) for t in (0,1)))
        assert raw[k][0]<=v<=raw[k][1]
        raw[k]=v,v
    for n in range(3):
        z={k:v for k,v in raw.items() if len(k[0])==n}
        assert all(x>start or y<start for x,y in z.values())
        best=max(x for x,y in z.values())
        win=[k for k,(x,y) in z.items() if y>=best]
        assert all(z[k]==(best,best) for k in win)
        print('occupied',n,'assignments',len(z),'increasing',sum(x>start for x,y in z.values()),'winners',len(win),'maximum',*L.bounds(best,36))
        for k in win:print('exact',seq.index(k),'added occupations',tuple(C.V[i] for i in k[0]),'added vacancies',tuple(C.V[i] for i in k[1]))
        if n==0:print('improving vacancy pairs',sorted(tuple(C.V[i] for i in k[1]) for k,(x,y) in z.items() if x>start))
        print('occupation sets among improvements',sorted({tuple(C.V[i] for i in k[0]) for k,(x,y) in z.items() if x>start})[:8])
    print('PASS simultaneous substitutions',len(raw),'second counts',len(occ))
if __name__=='__main__':
    cmd=sys.argv[1]
    if cmd=='moments':
        for x in request():print(x)
    elif cmd=='inspect':inspect()
    elif cmd=='request':L.request(0,(None,None,[key(z) for z in choose()]))
    elif cmd=='other':S.emit(18,lambda _:list(map(alt,choose())))
    elif cmd=='verify':verify()
    else:raise ValueError(cmd)

