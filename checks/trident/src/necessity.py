"""Two explicit comparisons force the seven sites of a common vacancy list."""
from moves import *
from itertools import permutations
def examples():
    shared=((-2,-1,0),(-2,0,1),(-1,0,0),(0,0,3),(0,3,0),(3,0,0))
    for more in [((-2,0,-1),(-1,0,1),(0,0,1)),((-2,1,0),(-1,-1,0),(0,-1,0))]:
        yield ((1,1,1),2,((-3,0,0),),tuple(sorted(shared+more)))
def jobs():
    for j,key in enumerate(examples()):
        assert direct(encode(key))
        q,r,on,off=key
        inner=[t for t in off if L.distance(t)<3]
        assert len(inner)==3
        for h,a in enumerate(inner):
            for bit in (0,1):
                pins={**dict.fromkeys(on,1),**dict.fromkeys((t for t in off if t!=a),0),q:bit}
                assert len(pins)==10
                yield 3*j+h,bit,pins,a
def request():
    for row in Path('candidate/weights.txt').read_text().splitlines():
        print(*(n for v in row.split()[:5] for n in (Q(v).numerator,Q(v).denominator)))
    for j,bit,pins,b in jobs():
        print(j,bit,1,len(pins),len(L.fields))
        for t,x in sorted(pins.items()):print(*t,x)
        print(*L.fields)
def second(k):
    out=[]
    for key in examples():
        m,r,q,w=encode(key)
        out.append(S.rep(q,r,m,w))
    return out
def readall():
    spec={(j,bit):(pins,a) for j,bit,pins,a in jobs()}
    tot={};marg={}
    for t in Path('proof/necessary.txt').read_text().splitlines():
        i,j,bit,z,*v=map(int,t.split())
        assert 0<z<L.Z[i] and i in L.fields and len(v)==63 and (j,bit) in spec and (j,bit,i) not in tot
        tot[j,bit,i]=z
        pins,b=spec[j,bit]
        for x,n in zip(L.window,v,strict=True):
            assert 0<=n<=z
            if x in pins:assert n==z*pins[x]
            marg[j,bit,i,x]=n
    assert len(tot)==120
    return tot,marg
def check():
    tot,marg=readall()
    alt=[tuple(map(int,s.split())) for s in Path('proof/necessarysecond.txt').read_text().splitlines()]
    assert len(alt)==50 and {i:n for k,j,h,i,n in alt if k==0}=={i:L.Z[i] for i in L.fields}
    raw={(j,h,i):z for k,j,h,i,z in alt if k==24}
    assert len(raw)==40
    for i,h,p,a in jobs():
        assert all(tot[i,h,t]-marg[i,h,t,a]==raw[i//3,h,t] for t in L.fields)
    print('independent original branch totals 40 release identities 120')
    trials=0
    six=set(permutations((-2,0,1)))
    for j,key in enumerate(examples()):
        q,r,on,off=key
        inner=[t for t in off if L.distance(t)<3]
        v=vscore(tuple(tuple(raw[j,h,i] for i in L.fields) for h in (0,1)))
        assert base<v<goal and q==(1,1,1)
        print('source',j,*L.bounds(v,30),key)
        used=set(on+off+(q,))
        dest=[C.V[i] for i in sorted(C.O) if C.V[i] not in used]
        assert len(dest)==30
        Z=set();bwin=set()
        for t,a in enumerate(inner):
            m=3*j+t
            gain=[]
            for x in dest:
                for bit in (0,1):
                    data=tuple(tuple(marg[m,h,i,x] if bit else tot[m,h,i]-marg[m,h,i,x] for i in L.fields) for h in (0,1))
                    assert min(map(min,data))>0
                    u=vscore(data)
                    assert 0<=u<=1 and u!=v
                    trials+=1
                    if u>v:
                        gain.append((x,bit))
                        if not bit:Z.add(x)
                        if L.distance(a)==2:bwin.add((x,bit))
            print('release',a,'improvements',gain)
        frames=[{tuple(x[t] for t in p) for x in Z} for p in permutations(range(3))]
        print('vacant destinations',len(Z),'union',sorted(set.union(*frames)),'intersection',sorted(set.intersection(*frames)))
        if j==0:
            assert len(Z)==1 and set.union(*frames)==six
            assert len(bwin)==1 and next(iter(bwin))[1]==1
            assert set(permutations(next(iter(bwin))[0]))==set(permutations((-3,0,0)))
        else:
            assert six.isdisjoint(set.union(*frames))
            assert set.intersection(*frames)=={(-1,-1,-1)}
    assert trials==360
    print('PASS two examples and all 360 trials')
if __name__=='__main__':
    op=sys.argv[1]
    if op=='other':S.emit(24,second)
    else:{'request':request,'verify':check}[op]()
