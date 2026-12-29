"""A sharp structural implication for unforced responses above the retained cutoff."""
from threshold import *
from joint import get
from contextlib import redirect_stdout
import io
def onrays(u):
    m,r,q,w=u
    a,d=pts(m&F);b,=pts(m&B)
    tips={C.index(tuple(3*x for x in C.V[t])) for t in (a,d)}
    return (r==2 and q in C.O and b in C.N[a]&C.N[d] and w&~(1<<q)==C.mask(tips) and q not in tips)
def geom(key):
    q,r,on,off=key
    if L.distance(q)!=3 or r!=2 or len(on)!=2:return False
    if not all(3 in map(abs,v) for v in on):return False
    a,d=[tuple(x//3 for x in v) for v in on]
    return a in off and d in off and tuple(x+y for x,y in zip(a,d)) in off
@lru_cache(None)
def chosen(_=22):
    z={canon(u):(a,b) for u,(a,b) in possible(10).items() if direct(u) and not onrays(u)}
    lb=max(a for a,b in z.values());assert lb>base
    return {key:z[key] for key in sorted(z) if z[key][1]>=lb}
def other(k):
    out=[]
    for key in chosen():
        m,r,q,w=encode(key);assert decode((m,r,q,w))==key
        out.append(S.rep(q,r,m,w))
    return out
def sharp(end):
    S.check(22,other,'sharp')
    data={(j,b,i):t for i,j,b,t,w in (map(int,line.split()) for line in Path('proof/sharpcounts22.txt').read_text().splitlines())}
    alt={(j,b,i):n for t,j,b,i,n in (map(int,s.split()) for s in Path('proof/sharpsecond22.txt').read_text().splitlines()) if t==22}
    assert data==alt and len(data)==len(chosen())*20
    values={}
    for j,(key,(lo,hi)) in enumerate(chosen().items()):
        pair=tuple(tuple(data[j,b,i] for i in L.fields) for b in (0,1))
        score=(-1)**(1+L.distance(key[0]))*vscore(pair)
        assert lo<=score<=hi
        values[key]=score
        print('exception',j,*L.bounds(score,36),key)
    boundary=max(values.values())
    across=[]
    for k in range(11,end+1):
        across.extend(t for t in get(k) if t[3]!='forced')
    othermax=max(t[4] for t in across)
    assert othermax>base and othermax<boundary<goal
    print('outside shared geometry',*L.bounds(othermax,36),'winners',[(t[0],t[1]) for t in across if t[4]==othermax])
    print('nonaligned maximum',*L.bounds(boundary,36),'winners',[j for j,key in enumerate(chosen()) if values[key]==boundary])
    above=[];strict=[];sizes=Counter();shapes=Counter();on2=[];bad=[]
    for k in range(10,end+1):
        with redirect_stdout(io.StringIO()):refined=read(k)
        for u,(a,b) in sorted(possible(k).items()):
            if b>=goal or direct(u):
                key=canon(u)
                if key in refined:a=b=refined[key]
                if key in values:a=b=values[key]
                assert onrays(u)==geom(key)
                if direct(u):
                    assert a>base or b<base
                    if a>base:
                        sh=shape(u)
                        shapes[sh]+=1
                        if not (sh[0]==2 and sh[1] in ((2,1,0),(1,1,1)) and sh[2]==sh[3]==sh[5]==0 and sh[4] in (1,2)):bad.append(u)
                    if onrays(u):
                        assert k==10
                        assert a>boundary or b<boundary
                        if a>boundary:
                            above.append(u)
                            print('aligned',*u,'bounds',L.bounds(a,15)[0],L.bounds(b,15)[1])
                    elif k==10:assert b<=boundary or b<max(y[0] for y in chosen().values())
                if b<goal:continue
                assert a>goal
                if direct(u):strict.append(u)
                tips=[t for t in pts(u[3]&~(1<<u[2])) if t in TIPS]
                perpendicular=len(tips)==2 and sum(x*y for x,y in zip(C.V[tips[0]],C.V[tips[1]]))==0
                sh=shape(u)
                tag=(k,sh[0],sh[2],sh[3],sh[4],sh[5],perpendicular,direct(u))
                sizes[tag]+=1;on2.append(u)
    print('unforced above sharp cutoff',*count(above),'above 0.98',*count(strict))
    assert set(strict)<=set(above)
    print('above 0.98 total',*count(on2),'reductions',len({stripped(decode(u)) for u in on2}))
    print('occupations at 0.98',sorted(sizes.items()))
    print('unforced shapes at 0.97',sorted(shapes.items()),'exceptions',len(bad))
    print('PASS sharp implication through',end)
if __name__=='__main__':
    if sys.argv[1]=='request':L.request(22,(None,None,chosen()))
    elif sys.argv[1]=='other':S.emit(22,other)
    else:sharp(int(sys.argv[2]))
