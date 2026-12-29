"""Certify thresholds, possible single improvements, direction, orbit sizes and controls."""
from moves import *
import ast
def archived():
    old=Path('../second/proof')
    info={};vals={}
    first={(j,b,i):n for i,j,b,n,w in (map(int,line.split()) for line in (old/'raycounts13.txt').read_text().splitlines())}
    other={(j,b,i):n for t,j,b,i,n in (map(int,line.split()) for line in (old/'raysecond13.txt').read_text().splitlines()) if t==13}
    assert first==other and len(first)==160
    for line in (old/'rays.log').read_text().splitlines():
        if not line.startswith('ray candidate '):continue
        s,a=line.split(' query ');q,a=a.split(' root ');r,a=a.split(' occupied ');on,off=a.split(' vacant ')
        j=int(s.split()[2]);l,h=map(Q,s.split()[-2:])
        key=(ast.literal_eval(q),int(r),ast.literal_eval(on),ast.literal_eval(off))
        pair=tuple(tuple(first[j,b,i] for i in L.fields) for b in (0,1))
        val=(-1)**(1+L.distance(key[0]))*vscore(pair)
        assert l<=val<=h and L.distance(key[0])==3 and key[1]==2
        info[j]=key,pair
        vals[j]=val
    assert len(vals)==8 and vals[7]>vals[4]>vals[6]>vals[5]>goal
    return info,vals
controls,ref=archived()
ray=ref[5]
def rays(u):
    m,r,q,w=u
    if r!=2 or q not in C.O or w.bit_count()!=3 or w&I:return False
    x,y=pts(w^(1<<q))
    if {x,y}-TIPS or sum(a*b for a,b in zip(C.V[x],C.V[y])):return False
    return all(max(sum(a*b for a,b in zip(C.V[z],C.V[t])) for t in (x,y))==3*C.norm(C.V[z]) for z in pts(m&I))
@lru_cache(None)
def prepare(k):
    req=defaultdict(list);s={}
    def need(u,l,h):req[canon(u)].append((l,h))
    for u,(l,h) in possible(k).items():
        ok=direct(u)
        if (ok and l<=base<=h) or l<=goal<=h or l<=ray<=h:need(u,l,h)
        if not ok:continue
        trials=list(propose(u))
        s[u]=trials
        if not any(a>h for _,_,a,b in trials):
            for _,v,a,b in trials:
                if b>=l and a<=h:
                    need(u,l,h);need(v,a,b)
    return dict(sorted(req.items())),s
def secondary(k):
    out=[]
    for key in prepare(k)[0]:
        m,r,q,w=encode(key)
        assert decode((m,r,q,w))==key
        out.append(S.rep(q,r,m,w))
    assert len(set(out))==len(out)
    return out
def read(k):
    req=prepare(k)[0]
    V={}
    if not req:return V
    S.check(k,secondary,'bound')
    A={}
    for line in Path(f'proof/boundcounts{k}.txt').read_text().splitlines():
        i,j,b,n,t=map(int,line.split())
        assert i in L.fields and j in range(len(req)) and b in (0,1) and 0<=t<=n<=L.Z[i] and n>0
        assert (j,b,i) not in A
        A[j,b,i]=n
    other={(j,b,i):n for t,j,b,i,n in (map(int,s.split()) for s in Path(f'proof/boundsecond{k}.txt').read_text().splitlines()) if t==k}
    assert A==other and len(A)==len(req)*20
    for j,key in enumerate(req):
        pair=tuple(tuple(A[j,b,i] for i in L.fields) for b in (0,1))
        z=(-1)**(1+L.distance(key[0]))*vscore(pair)
        assert 0<z<1 and all(a<=z<=b for a,b in req[key])
        V[key]=z
        print('boundary',k,j,*L.bounds(z,36),key)
    return V
def size(u):
    m,r,q,w=u
    return 48//sum(g[q]==q and C.flip(m,g)==m and C.flip(w,g)==w for g in C.mov)
def count(a):
    t=list(a);return len(t),sum(size(u) for u in t)
def verify(k):
    req,choices=prepare(k);values=read(k)
    def loc(u,a,b):
        if req and canon(u) in values:return (values[canon(u)],)*2
        return a,b
    bins=defaultdict(list);profiles=defaultdict(list);stats={}
    for u,(lo,hi) in sorted(possible(k).items()):
        l,h=loc(u,lo,hi)
        ok=direct(u)
        for t,x in [('98',goal),('ray',ray),('97',base)]:
            if t=='97' and not ok:continue
            assert l>x or h<x
            if l>x:
                bins[t].append(u)
                if ok:bins['clean'+t].append(u)
                if P.status(k,u)=='new':bins['new'+t].append(u)
                if t=='ray' and not rays(u):bins['outside'].append(u)
        if not ok or h<base:continue
        assert l>base
        targets=[]
        for move,v,a,b in choices[u]:
            x,y=loc(v,a,b)
            targets.append((move,v,x,y))
        gains=[item for item in targets if item[2]>h]
        if not gains:
            assert all(y<=l for i,v,x,y in targets)
            bins['blocked97'].append(u)
            if l>goal:bins['blocked98'].append(u)
            print('no improvement',k,*u,'source',float(l),float(h),'upper',float(max([base]+[b for _,_,a,b in targets])),canon(u))
        test=[(a,j,z,direct(v),x-h,x) for (a,j,z),v,x,y in gains]
        stats[u]=test
        for t,x in [('97',base),('98',goal)]:
            if l<=x:continue
            profiles[t].append(shape(u))
            if not any(not v[2] for v in test):bins['noProvenVacancy'+t].append(u)
            if not any(v[3] for v in test):bins['noProvenClean'+t].append(u)
            if not any(v[0] in C.F for v in test):bins['noProvenF'+t].append(u)
            if not any(v[0] in C.B for v in test):bins['noProvenB'+t].append(u)
        if l>goal:
            print('high',k,*u,'status',P.status(k,u),'proven',len(test),'vacant',sum(not v[2] for v in test),'clean',sum(v[3] for v in test),'F',sum(v[0] in C.F for v in test))
    for name in ['98','clean98','new98','ray','cleanray','outside','97','new97','blocked97','blocked98',*[p+s for p in ['noProvenVacancy','noProvenClean','noProvenF','noProvenB'] for s in ('97','98')]]:
        print('size',k,name,*count(bins[name]))
    for t in ['97','98']:
        print('shapes',k,t,sorted(Counter(profiles[t]).items()))
        moves=[stats[u] for u in bins['clean'+t] if stats[u]]
        if moves:
            print('minima',k,t,'strict',min(len(m) for m in moves),'gain',L.bounds(min(max(z[-2] for z in m) for m in moves),18)[0],'target',L.bounds(min(max(z[-1] for z in m) for m in moves),18)[0])
    print('PASS thresholds',k)
def collect(end):
    cnt=defaultdict(Counter)
    for k in range(20,end+1):
        lines=C.logs('threshold'+str(k))
        assert lines[-1]==['PASS','thresholds',str(k)]
        for r in lines:
            if r[0]=='size':
                assert int(r[1])==k and len(r)==5
                cnt[r[2]].update(classes=int(r[3]),labels=int(r[4]))
    for name,x in cnt.items():print('all',name,x['classes'],x['labels'])
    print('PASS aggregate threshold counts',end)
if __name__=='__main__':
    cmd=sys.argv[1];k=int(sys.argv[2])
    if cmd=='request':
        data=prepare(k)[0]
        if data:L.request(k,(None,None,data))
    elif cmd=='other':
        if prepare(k)[0]:S.emit(k,secondary)
    elif cmd=='verify':verify(k)
    elif cmd=='collect':collect(k)
    else:raise AssertionError
