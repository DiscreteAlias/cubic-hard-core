"""Exact second moves after every strict first improvement of the selected source."""
from escape import *
@lru_cache(None)
def choices():
    pair,raw=table()
    src=vscore(raw)
    out=[];bad=obstacles()
    for j,a in enumerate(holes):
        for i in dest:
            for bit in (0,1):
                v=pair(j,i,bit)
                if min(map(min,v))<=0 or vscore(v)<=src:continue
                x=dict.fromkeys(on,1)|dict.fromkeys(off,0);del x[a];x[i]=bit
                event=q,r,tuple(sorted(t for t in x if x[t])),tuple(sorted(t for t in x if not x[t]))
                y=encode(event)
                out.append(((a,i,bit),x,v,direct(y),canon(y) in bad))
    return sorted(out,key=lambda d:-vscore(d[2]))
def cases():
    for j,(_,pins,*_) in enumerate(choices()):
        other=sorted(t for t in pins if L.distance(t)<3)
        assert len(other)==2
        for idx,h in enumerate(other):
            for spin in (0,1):
                p=pins.copy();del p[h];p[q]=spin
                yield 2*j+idx,spin,p,h
def ask():
    for row in Path('candidate/weights.txt').read_text().splitlines():
        print(*(n for v in row.split()[:5] for n in (Q(v).numerator,Q(v).denominator)))
    for t,s,p,h in cases():
        print(t,s,1,len(p),10)
        for pt,x in sorted(p.items()):print(*pt,x)
        print(*L.fields)
def check():
    data={};idx={(t,s):(p,h) for t,s,p,h in cases()}
    for l in Path('proof/chains.txt').read_text().splitlines():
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
    z=Counter();success=[]
    for j,(step,pins,original,clean,old) in enumerate(choices()):
        val=vscore(original)
        win=[]
        dest2=[x for x in L.W if L.distance(x)==3 and x!=q and x not in pins]
        assert len(dest2)==29
        for t in [2*j,2*j+1]:
            h=idx[t,0][1]
            assert totals(t,h,pins[h])==original
            for i in dest2:
                for bit in (0,1):
                    pair=totals(t,i,bit)
                    blocked=bool(bit and any(L.distance(x,i)==1 and b for x,b in idx[t,1][0].items()))
                    if blocked:assert max(map(max,pair))==0;continue
                    assert min(map(min,pair))>0
                    new=vscore(pair);assert 0<=new<1
                    win.append((new,h,i,bit))
                    if new>val:
                        y=pins.copy();del y[h];y[i]=bit
                        success.append((j,tuple(sorted(y.items())),pair,(h,i,bit)))
        best=max(win);nw=sum(1 for y,*_ in win if y>val)
        assert (best[0]>val)==bool(nw)
        if old:assert best[0]<val
        print('step',j,*step,'value',*L.bounds(val,23),'unforced',int(clean),'old',int(old),'legal',len(win),'up',nw,'best',*L.bounds(best[0],23),'via',best[1:])
        z['proposed']+=116;z['legal']+=len(win);z['up']+=nw
        z['continuable']+=int(bool(nw));z['old']+=old;z['unforced']+=clean
        z['losing']+=best[0]<val;z['tie']+=best[0]==val
        z['clean_step_continuable']+=int(clean and nw>0)
    print('initial improvements',len(choices()),'second moves',sorted(z.items()))
    print('PASS integer census of improving two-step paths')
    return success
if __name__=='__main__':ask() if sys.argv[1]=='request' else check()
