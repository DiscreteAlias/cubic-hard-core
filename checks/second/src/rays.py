"""Census of all high comparisons with two interior sites. Determine an optimal cutoff."""
from collections import Counter,defaultdict
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import sys
import census as C
import leaders as L
import second as S
from joint import stripped,vscore
assert __debug__
F=C.mask(C.F);B=C.mask(C.B);O=C.mask(C.O)
TIPS={i for i in C.O if 3 in map(abs,C.V[i])}
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def pts(m):
    while m:
        s=m&-m
        yield s.bit_length()-1
        m^=s
def decode(u):
    m,r,q,w=u
    key=C.V[q],r,tuple(C.V[i] for i in pts(w&~(1<<q))),tuple(C.V[i] for i in pts(m^w))
    return key
def predicate(u):
    m,r,q,w=u
    if r!=2 or q not in C.O or w.bit_count()!=3 or w&~O:return False
    x,y=pts(w^(1<<q))
    if x not in TIPS or y not in TIPS or dot(C.V[x],C.V[y]):return False
    return all(max(dot(C.V[v],C.V[t]) for t in (x,y))==3*C.norm(C.V[v]) for v in pts(m&~O))
def template(key):
    q,r,on,off=key
    if r!=2 or L.distance(q)!=3 or len(on)!=2:return False
    a,b=on
    if max(map(abs,a))!=3 or max(map(abs,b))!=3 or any(x*y for x,y in zip(a,b)):return False
    allowed={tuple(z*j//3 for z in y) for y in on for j in (1,2)}
    return len(allowed.intersection(off))==2
def sources(end):
    for family,domain,minimum in [('two',range(2,4),.96),('pair',range(2,8),.97),('second',range(4,end+1),.96)]:
        for k in domain:yield family,k,{9:.93,10:.93,11:.94}.get(k,minimum) if family=="second" else minimum
def read(family,k,floor):
    folder=Path('..',family,'proof')
    trace=(folder/f'sweep{k}.log').read_text().splitlines()
    assert trace[-1].startswith('completed ') and trace[-1].split()[1:3]==[str(k),'0']
    data=C.nums(trace[-1].split()[4:])
    assert all(not data[x] for x in ('low','high','pending','fail'))
    support=set()
    for line in (folder/f'near{k}.txt').open():
        m,r,q,w,x,y=line.split()
        lo=float.fromhex(x);hi=float.fromhex(y)
        support.add(m)
        assert 0<lo<=hi<1 and hi>=floor
        # The independent preliminary threshold in this audit is .98.
        if hi<.98:continue
        u=tuple(map(int,(m,r,q,w)));m,r,q,w=u
        assert m.bit_count()==11 and not w&~m and (m&F).bit_count()=={'two':2,'pair':1,'second':0}[family]
        assert (m&O).bit_count()==9 and (q==62 and r==3 or 0<=r<=2 and q<62 and w>>q&1)
        assert predicate(u)==template(decode(u))
        yield u,Q(lo),Q(hi),predicate(u)
    assert len(support)==data['peaks'],(family,k,len(support),data)
@lru_cache(None)
def pool(end):
    lists={(f,k):list(read(f,k,t)) for f,k,t in sources(end)}
    return lists
def report(end):
    for tag,rows in pool(end).items():
        def top(p):return max([0]+[h for u,l,h,t in rows if t==p])
        print(*tag,'rows',len(rows),'upper on pattern',float(top(True)),'outside',float(top(False)),'possible99',sum(h>=Q(99,100) for _,l,h,t in rows),'unresolved99',sum(l<=Q(99,100)<=h for _,l,h,t in rows))


def template_count():
    from itertools import combinations
    from math import comb
    total=0;labels=0
    for g in C.mov:
        n=0
        for i,j in combinations(sorted(TIPS),2):
            if dot(C.V[i],C.V[j]) or {g[i],g[j]}!={i,j}:continue
            inner=[C.index(tuple(x*h//3 for x in C.V[k])) for h in (1,2) for k in (i,j)]
            multiplicity=sum({a,b}=={g[a],g[b]} for a,b in combinations(inner,2))
            if not multiplicity:continue
            cycles=C.cycles(C.O-{i,j},g)
            singletons=sum(len(c)==1 for c in cycles)
            if not singletons:continue
            A=[1]+[0]*6;skip=True
            for c in cycles:
                d=len(c)
                if skip and d==1:
                    skip=False;continue
                for a in range(6,d-1,-1):A[a]+=A[a-d]
            n+=multiplicity*singletons*A[6]
        total+=n
        if g==list(range(63)):labels=n
    assert total%48==0 and labels==12*6*36*comb(35,6)
    return total//48,labels
def all_counts(end):
    out=[0,0]
    for j,kind in enumerate(('classes','labels')):
        sums=[]
        for fam in ['two','pair']:
            a,=[line.split() for line in Path(f'../{fam}/proof/reconcile.log').read_text().splitlines() if line.startswith(kind+' ')]
            sums.append(int(a[a.index('full')+1]))
        sums.append(sum(C.nums(s[3:])['full'] for s in C.logs('census') if s[0]=='kind' and s[2]==kind and int(s[1])<=end))
        out[j]=sum(sums)
    return tuple(out)
def sizes(keys):return len(keys),sum(len(L.orbit(key)) for key in keys)
def named(key):
    q,r,on,off=key
    return 'query %s root %s occupied %s vacant %s'%(q,r,on,off)
def encode(key):
    q,r,on,off=key
    w=C.mask(map(C.index,on))|((1<<C.index(q)) if q!=L.origin else 0)
    m=w|C.mask(map(C.index,off))
    return m,r,C.index(q),w
T1=((2,1,0),2,((-3,0,0),(0,-3,0)),((-2,-1,0),(-2,0,-1),(-2,0,1),(-1,-2,0),(0,-2,-1),(0,-2,1),(1,2,0),(3,0,0)))
cut=Q(99,100)
@lru_cache(None)
def shortlist(end):
    info=defaultdict(list);tag={}
    for t,rows in pool(end).items():
        for u,l,h,test in rows:
            if h<Q(988,1000):continue
            q,r,x,y=key=decode(u)
            assert encode(key)==u and len({*x,*y,q})==len(x)+len(y)+1
            key=min(L.orbit(key))
            assert tag.setdefault(key,t)==t and test==template(key)
            info[key].append((l,h))
    low={k:max(a for a,b in v) for k,v in info.items()}
    high={k:min(b for a,b in v) for k,v in info.items()}
    assert all(low[k]<=high[k] for k in info)
    clean={k:len(k[3])==len(stripped(k)[3]) for k in info}
    tests={'all':set(info),'unforced':{k for k in info if clean[k]},'outside':{k for k in info if not template(k)}}
    requests={T1}
    for keys in tests.values():
        bound=max(low[k] for k in keys)
        assert bound>Q(988,1000)
        requests.update(k for k in keys if high[k]>=bound)
    a=max(low[k] for k in tests['outside'])
    b=max(high[k] for k in tests['outside'])
    requests.update(k for k in info if high[k]>=a and low[k]<=b)
    requests.update(k for k in info if low[k]<=cut<=high[k] or
                    high[k]>=cut and template(k) and any(dot(k[0],v)>=0 for v in k[2]))
    return sorted(requests),info,low,high,clean,tests,tag
def reps(end):
    out=[]
    for key in shortlist(end)[0]:
        m,r,q,w=encode(key)
        assert decode((m,r,q,w))==key
        out.append(S.rep(q,r,m,w))
    assert len(set(out))==len(out)
    return out
def certify(end):
    keys,info,low,high,clean,tests,tag=shortlist(end)
    S.check(13,lambda _:reps(end),'ray')
    raw={}
    for line in Path('proof/raycounts13.txt').read_text().splitlines():
        i,j,b,n,t=map(int,line.split())
        assert i in L.fields and j in range(len(keys)) and b in (0,1) and 0<=t<=n<=L.Z[i] and n>0
        assert (j,b,i) not in raw
        raw[j,b,i]=n
    other={(j,b,i):n for t,j,b,i,n in (map(int,s.split()) for s in Path('proof/raysecond13.txt').read_text().splitlines()) if t==13}
    assert raw==other
    values={};partners={}
    for j,key in enumerate(keys):
        pair=tuple(tuple(raw[j,b,i] for i in L.fields) for b in (0,1))
        y=(-1)**(1+L.distance(key[0]))*vscore(pair)
        assert 0<y<1 and y!=cut and (key==T1 or all(l<=y<=h for l,h in info[key]))
        assert partners.setdefault(stripped(key),pair)==pair
        values[key]=y
        print('ray candidate',j,*L.bounds(y,36),named(key))
    assert Q('0.999752245136690423280429')<values[T1]<Q('0.999752245136690423280430')
    print('all two-interior comparisons through',end,'classes and labels',*all_counts(end))
    print('two-ray comparisons in full sector',*template_count())
    for label,cases in tests.items():
        b=max(low[k] for k in cases)
        candidates={k for k in cases if high[k]>=b}
        y=max(values[k] for k in candidates)
        assert b<=y<values[T1]
        winners={k for k in candidates if values[k]==y}
        print(label,'max',*L.bounds(y,36),'cases and labels',*sizes(winners),'indices',sorted(keys.index(k) for k in winners))
        print(label,'margin below T1',*L.bounds(values[T1]-y,24))
        print(label,'discarded edge below',L.bounds(b,24)[1])
    edge=max(values[k] for k in tests['outside'] if k in values)
    tail=set();ties=set()
    for k in info:
        if k in values:
            if values[k]>edge:tail.add(k)
            if values[k]==edge:ties.add(k)
        elif low[k]>edge:tail.add(k)
        else:assert high[k]<edge
    assert all(template(k) for k in tail)
    print('above sharp boundary',*sizes(tail),'reduced',*sizes({stripped(k) for k in tail}),'tied',*sizes(ties))
    for f in ['two','pair','second']:
        print(f,'above sharp boundary',*sizes({k for k in tail if tag[k][0]==f}))
    if end==12:
        n=list(all_counts(end))
        for j,t in enumerate(('classes','labels')):
            for i in range(4):
                a,=[r for r in C.logs('../../a11geo/disconnect') if r[:4]==['type',str(i),'all',t]]
                n[j]+=C.nums(a[4:])['all']
        print('at most two interior sites classes and labels',*n)
    above=set()
    for k in info:
        if k in values:ok=values[k]>cut
        else:
            assert low[k]>cut or high[k]<cut
            ok=low[k]>cut
        if ok:above.add(k)
    assert above<=tail and all(template(k) for k in above)
    for f in ['two','pair','second']:
        sub={k for k in above if tag[k][0]==f}
        print(f,'above 0.99',*sizes(sub),'unforced',*sizes([k for k in sub if clean[k]]))
    small={stripped(k) for k in above}
    print('all above 0.99',*sizes(above),'reduced',*sizes(small),'multiplicity',sorted(Counter(Counter(map(stripped,above)).values()).items()))
    print('unforced above 0.99',*sizes([k for k in above if clean[k]]))
    diff={k for k in above if any(dot(k[0],v)>=0 for v in k[2])}
    print('nonnegative query projection',*sizes(diff),'indices',sorted(keys.index(k) for k in diff),'reduced',*sizes({stripped(k) for k in diff}))
    print('PASS ray census and sharp boundary through',end)
if __name__=='__main__':
    cmd=sys.argv[1];end=int(sys.argv[2])
    if cmd=='overview':report(end)
    elif cmd=='request':L.request(13,(None,None,shortlist(end)[0]))
    elif cmd=='other':S.emit(13,lambda _:reps(end))
    elif cmd=='verify':report(end);certify(end)
    else:raise AssertionError

