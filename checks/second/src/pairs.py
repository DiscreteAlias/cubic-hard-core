"""Double changes on all strict single-change failures. Keep all original outer pins."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
from functools import lru_cache
import sys,ast,contextlib,io
from rays import L,C,O,Q,encode,pts,decode,named
import floor,jump
from sparse import sub,score,add,nil
from both import small
assert __debug__
def outer(key):
    q,r,a,b=key
    assert r==2 and L.distance(q)==3
    fixed=(q,r,tuple(t for t in a if L.distance(t)==3),tuple(t for t in b if L.distance(t)==3))
    return min(L.orbit(fixed))
def sources():
    with contextlib.redirect_stdout(io.StringIO()) as f:fail,new=floor.resolve(12,True)
    assert f.getvalue() in Path('proof/floor.log').read_text()
    raw=jump.pool(12)
    rows=[(jump.canon(u),l,h) for u,(l,h,k,t) in raw.items() if l>jump.base and jump.canon(u) in fail]
    assert len(rows)==len(fail) and {k for k,l,h in rows}==fail
    for key,l,h in sorted(rows):
        print(repr((key,int(key in new),float(l).hex(),float(h).hex())))
def groups():
    rows=defaultdict(list)
    for s in Path('proof/failures.txt').read_text().splitlines():
        key,tag,l,h=ast.literal_eval(s)
        rows[outer(key)].append((key,tag,Q(float.fromhex(l)),Q(float.fromhex(h))))
    return rows
def parts(x):
    m,r,q,w=encode(x)
    assert m.bit_count()==9 and (m&O)==m and q in C.O and r==2 and m>>q&1 and w>>q&1
    return w^(1<<q),m^w,1<<q,tuple(pts(O&~m))
def summary():
    d=groups()
    print(len(d),'outer restrictions',sum(map(len,d.values())),'classes')
    print('shapes',Counter((key[0],key[2]) for key in d))
    for k in sorted(d,key=lambda k:min(row[2] for row in d[k]))[:3]:print(k,len(d[k]))
    print('from',min(float(row[2]) for k in d for row in d[k]),'to',max(float(row[3]) for k in d for row in d[k]))
def sites(key):
    on,off,q,avail=parts(key)
    assert all(max(map(abs,v))==3 for v in key[2])
    return tuple(i for i in avail if min(L.distance(C.V[i],v) for v in key[2])==2 or 3 in map(abs,C.V[i]))
def requests(keys,full=False):
    out=set()
    for k in keys:
        on,off,q,avail=parts(k)
        if not full:avail=sites(k)
        for n in range(3):
            for subset in combinations(avail,n):
                m=C.mask(subset)|on
                out.update(m|t for t in small(off|q))
    return out
def emit(keys,full=False):
    for m in sorted(requests(keys,full)):print(m)
def parse(path,required):
    row={}
    for line in Path('proof/'+path+'.txt').open():
        m,*w=map(int,line.split())
        required.remove(m)
        assert len(w)==4 and 0<w[0]<=w[1] and w[2]<=w[3] and max(map(abs,w))<44*10**14
        row[m]=tuple(w)
    assert not required
    return row
def targets(k,mom,full=False):
    on,off,q,avail=parts(k)
    if not full:avail=sites(k)
    @lru_cache(None)
    def paired(u):
        x=y=nil
        for z in small(off):
            b=mom[on|u|z|q]
            a=sub(mom[on|u|z],b)
            f=sub if z.bit_count()%2 else add
            x=f(x,a);y=f(y,b)
        return x,y
    out={}
    for a,b in combinations(avail,2):
        d=(1<<a)|(1<<b)
        for occ in small(d):
            x=y=nil
            for v in small(d^occ):
                i,j=paired(occ|v)
                f=sub if v.bit_count()%2 else add
                x=f(x,i);y=f(y,j)
            l,h=score(x,y)
            assert 0<l<=h<1
            out[occ,d^occ]=l,h
    return out
def describe(m):return tuple(C.V[t] for t in pts(m))
def check(full=False):
    d=groups()
    mom=parse('options',requests(d))
    types=Counter();left=[];best_lows=[];direct=[]
    for k,rows in sorted(d.items()):
        cand=targets(k,mom)
        lo,hi=max(x[2] for x in rows),max(x[3] for x in rows)
        best=max((l,m,v) for (m,v),(l,h) in cand.items() if not m)
        assert best[0]-hi>Q(597,100000) and best[0]>Q(97615,100000)
        best_lows.append((best[0]-hi,best[0],k))
        for key,tag,u,w in rows:
            bucket=min([10]+[m.bit_count() for (m,v),(l,h) in cand.items() if l>w])
            types[bucket]+=1
        if best[0]<=hi:left.append(k)
        if any(l>hi and not m for (m,v),(l,h) in cand.items()):direct.append(k)
    print('groups',len(d),'moments',len(mom),'proved by minimal occupied count',types,'left',len(left),'vacancies',len(direct))
    print('lowest confirmed gain from two vacancies',*L.bounds(min(best_lows)[0],30),'score',*L.bounds(min(best_lows)[1],30),min(best_lows)[2])
    print('lowest confirmed score',*L.bounds(min(v for _,v,_ in best_lows),30))
    for k in left[:4]:print('pending',k)
    assert len(d)==119 and types=={0:128} and not left and len(direct)==len(d)
    print('PASS each strict obstruction has a two-vacancy improvement')
    return left

if __name__=='__main__':
    {'sources':sources,'summary':summary,'emit':lambda:emit(groups()),'check':check}[sys.argv[1]]()
