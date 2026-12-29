"""Independent exact branch check using binary search and arbitrary-precision sums."""
from sample import fields,norm,o,ball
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
    else:fd=os.open(f'work/g{k}.bin',os.O_RDONLY)
    data=mmap.mmap(fd,0,access=mmap.ACCESS_READ)
    os.close(fd)
    return data
class Values:
    def __init__(self,k):
        self.k=k
        self.base=[0]
        for s in Path(f'proof/masks{k}.log').read_text().splitlines()[1:-1]:
            self.base.append(self.base[-1]+int(s.split()[3]))
        self.m=view(k,True)
        self.x=view(k,False)
        self.width=C.D.width(k)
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
def run(k):
    import peaks as P
    from domains import need
    global data
    data={s:Values(s) for s in need(k)}
    maps.cache_clear();raw.cache_clear()
    items=list(P.classes(k)[0])
    if not items:
        print('no contenders',k)
        return
    t={(j,b,i):(n,r) for i,j,b,n,r in (map(int,x.split()) for x in Path(f'proof/counts{k}.txt').read_text().splitlines())}
    assert len(t)==20*len(items)
    count=0
    for j,(q,r,on,off) in enumerate(items):
        for b in (0,1):
            pins={**dict.fromkeys(on,1),**dict.fromkeys(off,0)}
            if q!=o:pins[q]=b
            y=event(pins)
            for st in ([0,1,2] if r==2 else [b if q==o else r]):
                def field(i):
                    n,a=t[j,b,i]
                    return Q((n-a,a,n)[st],L.Z[i])
                m={i:field(i) for i in fields}
                bx=[(y[z] if st!=1 else 0)+(y[z+4] if st else 0) for z in range(4)]
                for l,h,d in [(0,1,L.w),(2,3,L.d)]:
                    x=M*L.dot(d,m)
                    assert bx[l]<=x<=bx[h],(j,k,r,b,st,bx,x)
                count+=1
    print('PASS exact branch enclosures',k,'candidates',len(items),'branches',count,'moments',*[len(s.used) for s in data.values()])
    for obj in data.values():obj.m.close();obj.x.close()
if __name__=='__main__':
    for k in map(int,sys.argv[1:]):run(k)

