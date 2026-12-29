"""Continue every strictly improving path up to the all-outer profile."""
from chains import *
from chains import check as step2
import io,contextlib
@lru_cache(None)
def states():
    with contextlib.redirect_stdout(io.StringIO()):surv=step2()
    p={};g=defaultdict(list)
    for j,x,y,step in surv:
        assert p.setdefault(x,y)==y
        g[x].append((j,step))
    return [(k,p[k],g[k]) for k in sorted(p)]
def tailtasks():
    for k,(p,_,_) in enumerate(states()):
        x=dict(p)
        left,=[t for t in x if L.distance(t)<3]
        del x[left];assert len(x)==9
        for b in (0,1):yield k,b,x|{q:b},left
def request3():
    for row in Path('candidate/weights.txt').read_text().splitlines():
        print(*(n for v in row.split()[:5] for n in (Q(v).numerator,Q(v).denominator)))
    for t,s,p,h in tailtasks():
        print(t,s,1,len(p),10)
        for pt,x in sorted(p.items()):print(*pt,x)
        print(*L.fields)
def verify3():
    data={};idx={(t,s):(p,h) for t,s,p,h in tailtasks()}
    for l in Path('proof/finish.txt').read_text().splitlines():
        i,t,s,n,*cells=map(int,l.split())
        assert i in L.fields and (t,s) in idx and (i,t,s) not in data
        assert len(cells)==63 and 0<=min(cells)<=max(cells)<=n and 0<n<L.Z[i]
        u=dict(zip(L.window,cells))
        assert all(u[x]==z*n for x,z in idx[t,s][0].items())
        data[i,t,s]=n,u
    assert len(data)==len(idx)*10
    def totals(t,x,b):
        def col(i,s):
            a,d=data[i,t,s]
            return d[x] if b else a-d[x]
        return tuple(tuple(col(i,s) for i in L.fields) for s in range(2))
    z=Counter();winners=[];distinct={};pairmax=Q(0)
    for j,(x,original,prev) in enumerate(states()):
        pins=dict(x);h=idx[j,0][1]
        assert totals(j,h,pins[h])==original
        src=vscore(original);pairmax=max(src,pairmax)
        targets=[a for a in L.W if L.distance(a)==3 and a not in pins and a!=q]
        assert len(targets)==28
        results=[]
        for v in targets:
            for bit in (0,1):
                pair=totals(j,v,bit);assert min(map(min,pair))>0
                val=vscore(pair);assert 0<=val<1
                results.append((val,v,bit))
                if val>src:
                    step=(h,v,bit);ps=pins.copy();del ps[h];ps[v]=bit
                    assert distinct.setdefault(tuple(sorted(ps.items())),pair)==pair
                    for a,mid in prev:winners.append((val,a,mid,step))
        best=max(results);wins=sum(t[0]>src for t in results)
        print('state',j,'from',prev,'value',*L.bounds(src,22),'wins',wins,'best',*L.bounds(best[0],22),'via',h,*best[1:])
        z['tested']+=len(results);z['up']+=wins;z['paths']+=wins*len(prev);z['extend']+=int(wins>0)
        if any(k==0 for k,t in prev):
            assert src<pairmax or any(vscore(y)>src for x,y,g in states())
            print('greedy intermediate',*L.bounds(src,25),'best after',*L.bounds(best[0],25))
    print('paths at depth 2',sum(len(g) for x,y,g in states()),'states',len(states()),'maximum',*L.bounds(pairmax,25))
    print('third moves',sorted(z.items()),'endpoints',len(distinct))
    assert len(winners)==z['paths']
    if winners:
        best=max(t[0] for t in winners)
        print('full paths maximum',*L.bounds(best,25))
        for val,j,mid,step in sorted(winners):
            if val==best:print('optimal',choices()[j][0],mid,step)
    print('PASS complete strictly improving paths from the example')
if __name__=='__main__':request3() if sys.argv[1]=='request' else verify3()
