"""A concrete path to a previous obstruction and an alternative improving path."""
from pullback import *
key=((-1,-1,-1),2,((0,0,3),(0,1,1),(0,3,0)),((-3,0,0),(0,-3,0),(0,0,-3),(1,0,0),(1,0,1),(1,0,2),(2,0,1)))
q,r,on,off=key
u=encode(key)
holes=sorted(t for t in on+off if L.distance(t)<3)
dest=sorted(t for t in L.W if L.distance(t)==3 and t not in on+off+(q,))
assert len(holes)==3 and len(dest)==30 and canon(u)==key and direct(u)
def request():
    for row in Path('candidate/weights.txt').read_text().splitlines():
        print(*(n for z in row.split()[:5] for n in (Q(z).numerator,Q(z).denominator)))
    for j,a in enumerate(holes):
        for s in range(2):
            pins={q:s,**dict.fromkeys(on,1),**dict.fromkeys(off,0)}
            del pins[a]
            print(j,s,1,len(pins),10)
            for t,b in sorted(pins.items()):print(*t,b)
            print(*L.fields)
def table():
    data={}
    for line in Path('proof/escape.txt').read_text().splitlines():
        i,j,s,n,*m=map(int,line.split())
        assert i in L.fields and j in range(3) and s in (0,1) and 0<n<L.Z[i]
        assert len(m)==63 and min(m)>=0 and max(m)<=n and (i,j,s) not in data
        d=dict(zip(L.window,m))
        assert d[q]==n*s and all(d[t]==n*(t in on) for t in on+off if t!=holes[j])
        data[i,j,s]=n,d
    assert len(data)==60
    def pair(j,v,b):
        def f(i,s):
            n,d=data[i,j,s]
            return d[v] if b else n-d[v]
        return tuple(tuple(f(i,s) for i in L.fields) for s in range(2))
    raw,={pair(j,a,int(a in on)) for j,a in enumerate(holes)}
    return pair,raw
def verify():
    pair,raw=table()
    src=vscore(raw)
    assert base<src<goal
    l,h=readk(31)[key];assert l<=src<=h
    print('source',key,*L.bounds(src,32))
    old=obstacles();target={}
    for move,t,l,h in propose(u):
        assert move not in target
        target[move]=l,h
    results=defaultdict(dict)
    blocked=0
    for j,a in enumerate(holes):
        z=[]
        for i in dest:
            for bit in (0,1):
                v=pair(j,i,bit)
                y=(C.index(a),C.index(i),bit)
                if min(map(min,v))<=0:
                    assert y not in target and all(0<=min(x)==max(x) or min(x)>0 for x in v)
                    blocked+=1;continue
                val=vscore(v);assert 0<=val<1
                if val>base:assert y in target
                if y in target:
                    l,h=target[y];assert l<=val<=h
                v1=tuple(sorted((set(on)-{a})|({i} if bit else set())))
                v0=tuple(sorted((set(off)-{a})|({i} if not bit else set())))
                t=(q,r,v1,v0);w=encode(t)
                clean=direct(w);trap=canon(w) in old
                assert not trap or (clean and L.distance(a)==1)
                if trap:
                    l,h=old[canon(w)];assert l<=val<=h
                win=val>src;assert val!=src
                z.append((val,i,bit,clean,trap))
                for tag,test in [('all',True),('old',trap),('clean escape',clean and not trap),('second',L.distance(a)==2),('second vacancy',L.distance(a)==2 and not bit)]:
                    if test:results[tag][a,i,bit]=(val,clean,trap)
        print('release',a,'legal',len(z),'win',sum(t[0]>src for t in z),'old',sum(t[-1] for t in z),'clean win',sum(t[0]>src and t[-2] for t in z))
    assert 180==blocked+len(results['all'])
    for tag,d in results.items():
        high=max(t[0] for t in d.values());winners=[h for h,t in d.items() if t[0]==high]
        print(tag,'legal',len(d),'win',sum(t[0]>src for t in d.values()),'maximum',*L.bounds(high,32),'change',*L.bounds(high-src,20),'via',winners)
    assert len(results['old'])==5 and min(t[0] for t in results['old'].values())>src
    assert max(t[0] for t in results['second vacancy'].values())<src<max(t[0] for t in results['second'].values())
    print('PASS all 180 proposals with one release')
if __name__=='__main__':request() if sys.argv[1]=='request' else verify()
