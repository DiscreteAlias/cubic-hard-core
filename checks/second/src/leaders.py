"""Find all candidates for each maximum, request exact lattice counts, verify them."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from collections import defaultdict
import sys
assert __debug__
base=Path('../pkg10/pkg9')
sys.path[:0]=[str(base/'nine/peaks'),str(base/'pkg8/pkg7/pkg6/six/extensions')]
from check import reconstruct,distance,window,symmetries,origin,dot,bounds
w,d,p,_,law=reconstruct('candidate/weights.txt',base/'nine/peaks/counts.txt')
fields=list(w)
assert fields==list(range(9))+[37]
W=[v for v in window if v!=origin]
Z={int(line.split()[0]):int(line.split()[3]) for line in Path('../a11refit/lattice.txt').read_text().splitlines() if line.split()[1]=='all'}
assert all(Z[int(a)]==int(t) for a,f,b,t,*rest in (s.split() for s in (base/'nine/peaks/counts.txt').read_text().splitlines()) if f=='-1')
def pts(a):
    assert 0<=a<1<<62
    return tuple(t for i,t in enumerate(W) if a>>i&1)
def orbit(key):
    q,r,on,off=key
    return {(g[q],r,tuple(sorted(g[t] for t in on)),tuple(sorted(g[t] for t in off))) for g in symmetries}
def decode(k,mask,r,j,occ):
    m=pts(mask)
    assert len(m)==11 and not(occ&~mask)
    from census import anchors
    assert sorted(distance(v) for v in m)==[2,2]+[3]*9
    assert tuple(v for v in m if distance(v)==2)==tuple(W[i] for i in anchors(k))
    assert (j==62 and r==3) or (j in range(62) and r in range(3) and occ>>j&1)
    q=origin if j==62 else W[j]
    fixed=tuple(t for t in pts(occ) if t!=q)
    chosen=fixed+(q,)+((origin,) if r==1 else ())
    assert all(distance(u,t)>1 for i,u in enumerate(chosen) for t in chosen[:i])
    return (q,r,fixed,pts(mask^occ))
def get(k):
    records={}; lb=None;done=False
    for line in Path(f'proof/sweep{k}.log').read_text().splitlines():
        a=line.split()
        if a[0]=='retain':
            assert len(a)==7
            key=decode(k,*map(int,a[1:5]))
            l,h=map(F,map(float.fromhex,a[5:]))
            assert l<=h<1 and key not in records
            records[key]=(l,h)
        elif a[0]=='best_lower':
            assert lb is None
            lb=F(float.fromhex(a[1]))
        elif a[0]=='completed':
            assert not done and a[1:3]==[str(k),'0']
            done=True
        else:assert a[0] in ('progress','scalar','top','full','table')
    assert done and lb==max(l for l,h in records.values()) and lb>F(98,100)
    survivors=defaultdict(list)
    for key,(l,h) in records.items():
        if h>=lb:survivors[min(orbit(key))].append((key,l,h))
    return lb,records,dict(sorted(survivors.items()))
def request(k,data=None):
    lb,records,survivors=get(k) if data is None else data
    for row in Path('candidate/weights.txt').read_text().splitlines():
        print(*(n for v in row.split()[:5] for n in (F(v).numerator,F(v).denominator)))
    for a,(q,r,on,off) in enumerate(survivors):
        for b in range(2):
            pins=[(t,1) for t in on]+[(t,0) for t in off]+[(q,b)]
            if r in (0,1):pins.append((origin,r))
            print(a,b,0,len(pins),len(fields))
            for t,x in pins:print(*t,x)
            print(*fields)
def check(k,data=None,prefix=""):
    lb,records,survivors=get(k) if data is None else data
    print('domain',k,'reported',len(records),'final candidates',sum(map(len,survivors.values())),'classes',len(survivors))
    counts={}
    for s in Path(f'proof/{prefix}counts{k}.txt').read_text().splitlines():
        i,a,b,v,root=map(int,s.split())
        assert i in fields and b in (0,1) and 0<=a<len(survivors)
        assert (i,a,b) not in counts and 0<=root<=v<=Z[i] and v>0
        q,r,_,_=list(survivors)[a]
        if q==origin or r in (0,1):assert root==(b if q==origin else r)*v
        counts[i,a,b]=F(v,Z[i])
    assert len(counts)==20*len(survivors)
    values={}
    for a,key in enumerate(survivors):
        def score(b):
            f={i:counts[i,a,b] for i in fields}
            return dot(d,f)/dot(w,f)
        q,r,on,off=key
        value=(-1)**distance(q)*(score(1)-score(0))
        assert 0<=value<=1
        assert all(l<=value<=h for t,l,h in survivors[key])
        values[key]=value
        print('event',a,'images',len(orbit(key)),*bounds(value,32))
    mx=max(values.values())
    assert mx>=lb
    top=[key for key,v in values.items() if v==mx]
    print('maximum',*bounds(mx,36),'classes',len(top))
    for key in top:
        g=orbit(key)
        q,r,on,off=key
        S={t for t,l,h in survivors[key]}
        # Every row in this orbit that shares the canonical support must be present.
        sample=next(iter(S))
        def supp(t):
            u,_,x,y=t
            return (set(x)|set(y)|{u})-{origin}
        assert S=={t for t in g if supp(t)==supp(sample)}
        print('orbit',len(g),'on chosen support',len(S),'query',q,'root',r,'occupied',on,'vacant',off)
    print('discarded upper threshold strictly below',*bounds(lb,20))
    print('PASS exact maximum',k)
if __name__=='__main__':
    mode=sys.argv[1]
    for a in sys.argv[2:]:
        {'request':request,'verify':check}[mode](int(a))
