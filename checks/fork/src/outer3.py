"""Every replacement of the three fixed inner sites at the chosen example."""
from escape import *
from itertools import combinations
from math import comb
on0=tuple(t for t in on if L.distance(t)==3);off0=tuple(t for t in off if L.distance(t)==3)
assert (len(on0),len(off0),len(dest))==(2,5,30)
def subsets():
    for n in range(4):
        for t in combinations(dest,n):yield C.mask(map(C.index,t))
def grid():
    print(C.mask(map(C.index,on0)),C.mask(map(C.index,off0)),C.index(q),4526)
    for t in subsets():print(t)
def read():
    a={}
    for t,l in zip(subsets(),Path('proof/outer3.txt').open(),strict=True):
        y,*z=map(int,l.split());assert t==y and len(z)==8 and y not in a
        a[y]=z
    assert len(a)==4526
    return a
M=10**16
def score(a):
    p,P,d,D=a
    assert 0<p<=P and d<=D
    return Q(d,P if d>0 else p),Q(D,p if D>0 else P)
def values():
    data=read()
    for m in data:
        if m.bit_count()!=3:continue
        x=m
        while True:
            off=m^x;w=off;c=[0]*8
            while True:
                row=data[w|x]
                if w.bit_count()%2:
                    for i in range(8):c[i]-=row[i^1]
                else:
                    for i in range(8):c[i]+=row[i]
                if not w:break
                w=(w-1)&off
            l,h=score(c[:4]);a,b=score(c[4:])
            t=(q,2,tuple(sorted(on0+tuple(C.V[i] for i in pts(x)))),tuple(sorted(off0+tuple(C.V[i] for i in pts(off)))))
            yield t,l-b,h-a,c
            if not x:break
            x=(x-1)&m
@lru_cache(None)
def candidates():
    t=list(values())
    assert len(t)==comb(30,3)*8 and len(set(x[0] for x in t))==len(t)
    best=max(a for key,a,b,c in t)
    source=vscore(table()[1]);out={}
    for key,a,b,c in t:
        assert a<=b<1
        if a<=0 or b>=best or a<=source<=b:out[key]=a,b,c
    assert out
    return out
def ask1():L.request(79,(None,None,candidates()))
def other():
    d=S.law();print(len(d))
    for i,row in d.items():print(i,*(n for v in row for n in (v.numerator,v.denominator)))
    print(0,0,0,0)
    for j,(_,r,up,down) in enumerate(candidates()):
        for b in (0,1):
            p={q:b,**dict.fromkeys(up,1),**dict.fromkeys(down,0)}
            print(74,j,b,len(p))
            for x,s in sorted(p.items()):print(*x,s)
def verify():
    items=candidates()
    d={(j,b,i):n for i,j,b,n,t in (map(int,l.split()) for l in Path('proof/outer3-count.txt').read_text().splitlines())}
    e={(j,b,i):n for k,j,b,i,n in (map(int,l.split()) for l in Path('proof/outer3-other.txt').read_text().splitlines()) if k==74}
    assert d==e and len(d)==20*len(items)
    source=vscore(table()[1])
    truth={}
    print('rechecked',len(items),'branch counts',len(d))
    for j,(key,(x,y,c)) in enumerate(items.items()):
        pair=[]
        for b in (0,1):
            p={i:Q(d[j,b,i],L.Z[i]) for i in L.fields}
            for w,f in [(L.w,0),(L.d,2)]:assert c[b*4+f]<=M*L.dot(w,p)<=c[b*4+f+1]
            pair.append(tuple(d[j,b,i] for i in L.fields))
        z=vscore(pair)
        assert x<=z<=y and 0<=z<1
        truth[key]=z
    full=list(values());peak=max(truth.values())
    assert max(y for key,x,y,c in full if key not in truth)<peak
    for key,value in truth.items():
        if value==peak:print('optimum',*L.bounds(peak,32),'extra occupied',sorted(set(key[2])-set(on0)),'extra vacant',sorted(set(key[3])-set(off0)))
    win=0;tie=0
    for key,x,y,c in full:
        if key in truth:x=y=truth[key]
        assert x>source or y<source or x==y==source
        win+=int(x>source);tie+=int(x==y==source)
    print('signed gain at optimum',*L.bounds(peak-source,25))
    from chains import choices
    paths=[]
    for key,value in truth.items():
        if value!=peak:continue
        final=dict.fromkeys(key[2],1)|dict.fromkeys(key[3],0)
        for j,(step,mid,raw,clean,old) in enumerate(choices()):
            if not all(final.get(x)==b for x,b in mid.items() if L.distance(x)==3):continue
            if vscore(raw)>=value:continue
            changes=sorted((x,b) for x,b in final.items() if x not in mid)
            assert len(changes)==2
            print('step then pair',j,step,'mid',*L.bounds(vscore(raw),25),'release',sorted(x for x in mid if L.distance(x)<3),'add',changes)
            paths.append(j)
    assert paths
    print('PASS three simultaneous moves',len(full),'improve',win,'tie',tie)
if __name__=='__main__':globals()[sys.argv[1]]()
