"""Independent exact branch check using binary search and arbitrary-precision sums."""
from sample import blocks,fields,norm,o,ball
import leaders as L
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
import sys,struct,mmap
import census as C
assert __debug__ and L.fields==fields and L.window==ball
M=10**16
V={p:1<<j for j,p in enumerate(L.W)}
import os,subprocess
def view(k,mask):
    if mask:
        fd=os.memfd_create('masks')
        p=subprocess.check_output(['work/masks',str(k)],env=dict(os.environ,OUTPUT_FD=str(fd)),pass_fds=(fd,))
        assert p==Path(f'proof/masks{k}.log').read_bytes()
    else:fd=int(os.environ[f'TABLE{k}'])
    data=mmap.mmap(fd,0,access=mmap.ACCESS_READ)
    if mask:os.close(fd)
    return data
class Values:
    def __init__(self,k):
        self.k=k
        self.base=[0]
        for s in Path(f'proof/masks{k}.log').read_text().splitlines()[1:-1]:
            self.base.append(self.base[-1]+int(s.split()[3]))
        self.m=view(k,True)
        self.x=view(k,False)
        self.width=64 if k in (0,4,5) else 32
        assert len(self.m)==8*self.base[-1] and len(self.x)>=self.width*self.base[-1]
        self.used=set()
    def find(self,mask):
        d=mask.bit_count();lo,hi=self.base[d:d+2]
        while lo<hi:
            j=(lo+hi)//2
            p=struct.unpack_from('<Q',self.m,8*j)[0]
            if p==mask:
                self.used.add(j)
                x=struct.unpack_from('<'+'q'*(self.width//8),self.x,j*self.width)
                return x if self.width==64 else x+(0,)*4
            if p&((p^mask)&-(p^mask)):lo=j+1
            else:hi=j
        raise ValueError((self.k,mask))
@lru_cache(None)
def maps(inner):
    for k in data:
        idx=map(int,Path(f'proof/masks{k}.log').read_text().splitlines()[0].split()[3:6])
        dest=tuple(sorted(C.V[i] for i in idx if i>=0))
        h=[g for g in L.symmetries if tuple(sorted(g[x] for x in inner))==dest]
        if h:return k,h
    raise AssertionError(inner)
@lru_cache(65536)
def raw(sub):
    inside=tuple(v for v in sub if norm(v)<3)
    if any(L.distance(t,y)==1 for t in inside for y in sub):return (0,)*8
    outer=[v for v in sub if norm(v)==3]
    k,h=maps(inside)
    best=min(tuple(sorted(g[t] for t in outer)) for g in h)
    return data[k].find(sum(V[v] for v in best))
def event(pins):
    one=[v for v in pins if pins[v]]
    zero=[v for v in pins if not pins[v]]
    n=[0]*8
    for j in range(1<<len(zero)):
        val=raw(tuple(sorted(one+[v for i,v in enumerate(zero) if j>>i&1])))
        if j.bit_count()%2:
            for i in range(8):n[i]-=val[i^1]
        else:
            for i in range(8):n[i]+=val[i]
    return n
def read(which):
    spec={(j,b):pins for j,b,pins in blocks()}
    tot={};marg={}
    for line in Path('proof/check'+str(which)+'.txt').read_text().splitlines():
        i,j,b,n,*xs=map(int,line.split());assert i in fields and (j,b) in spec
        assert len(xs)==63 and 0<=min(xs)<=max(xs)<=n<=L.Z[i] and (i,j,b) not in tot
        tot[i,j,b]=n
        for t,v in zip(ball,xs):
            marg[i,j,b,t]=v
            if t in spec[j,b]:assert v==n*spec[j,b][t]
        if which:assert marg[i,j,b,o]==n
    assert len(tot)==len(spec)*len(fields)
    return tot,marg
def run(k):
    global data
    data={s:Values(s) for s in range(22) if 'TABLE'+str(s) in os.environ}
    maps.cache_clear()
    raw.cache_clear()
    tot,marg=read(0);root,rem=read(1)
    assert all(root[i,j,b]==marg[i,j,b,o] for i,j,b in root)
    branches=positive=0;records={}
    for j,b,pins in blocks():
        c,=[v for v in pins if norm(v)==2]
        a,=[v for v in pins if norm(v)==1]
        for v in ball:
            if norm(v)!=1 or v==a or C.kind(C.index(a),C.index(v),C.index(c))!=k:continue
            for x in (0,1):
                row=event({**pins,v:x})
                total={i:(marg[i,j,b,v] if x else tot[i,j,b]-marg[i,j,b,v]) for i in fields}
                occ={i:(rem[i,j,b,v] if x else root[i,j,b]-rem[i,j,b,v]) for i in fields}
                for r in range(3):
                    mass={i:Q([total[i]-occ[i],occ[i],total[i]][r],L.Z[i]) for i in fields}
                    box=[(row[t] if r!=1 else 0)+(row[t+4] if r else 0) for t in range(4)]
                    p,d=L.dot(L.w,mass),L.dot(L.d,mass)
                    assert box[0]<=M*p<=box[1] and box[2]<=M*d<=box[3]
                    ok=not x or (r!=1 and not any(L.distance(v,u)==1 for u,t in pins.items() if t))
                    assert bool(p)==ok
                    branches+=1
                    if p:
                        positive+=1;assert box[0]>0
                        records[j,b,v,x,r]=d/p
                    else:assert box==[0]*4
    scores=[s-records[j,1,v,x,r] for (j,b,v,x,r),s in records.items() if b==0 and (j,1,v,x,r) in records]
    assert min(scores)>=0 and max(scores)<=1
    assert branches==24*sum(C.kind(a,v,c)==k for a,c in [(12,3),(49,3),(25,3),(12,8),(49,8),(30,8)] for v in C.F-{a})
    assert all(t.used for t in data.values())
    print('domain',k,'moments',*(len(t.used) for t in data.values()),'branches',branches,'positive',positive,'pairs',len(scores),'sample_max',*L.bounds(max(scores),24))
    print('PASS exact branch enclosures',k)
if __name__=='__main__':
    for k in map(int,sys.argv[1:]):run(k)
