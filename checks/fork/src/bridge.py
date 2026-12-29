"""Lift the prescribed two-vacancy move from the previous second-shell study."""
from pullback import *
from outer3 import score
def family():
    out={}
    for t,(x,y) in bank()[1].items():
        m,r,q,w=t
        if m&F or r!=2 or q not in C.O or x<=base:continue
        if (w&B).bit_count()!=1 or w.bit_count()!=4 or not direct(t):continue
        tips=list(pts(w&O&~(1<<q)))
        if set(tips)-TIPS:continue
        a,b=(C.V[i]for i in tips)
        if sum(i*j for i,j in zip(a,b)):continue
        diag=C.V[next(pts(w&B))]
        if any(i+j!=3*k for i,j,k in zip(a,b,diag)):continue
        key=canon(t);add(out,key,Q(x),Q(y))
    assert len(out)==386 and set(obstacles())<=out.keys()
    return out
def paired(key):
    q,r,on,off=key
    tips=tuple(v for v in on if L.distance(v)==3)
    diagonal,=[v for v in on if L.distance(v)==2]
    up=tuple(tuple(i+j//3 for i,j in zip(diagonal,v)) for v in tips)
    assert len(set(up))==2 and set(up).isdisjoint((q,)+on+off)
    vac=tuple(sorted(up+tuple(v for v in off if L.distance(v)==3)))
    result=min(L.orbit((q,r,tips,vac)))
    assert direct(encode(result))
    return result
def checkend(end,mom):
    m,r,q,w=encode(end)
    assert r==2 and m==m&O and 1<<q&w and w.bit_count()==3
    box=[0]*8
    for b in range(2):
        on=w^((1-b)<<q);free=m^on;sub=free
        while True:
            v=mom[sub|on];s=sub.bit_count()%2
            for j in range(4):box[4*b+j]+=(-1 if s else 1)*v[j^s]
            if not sub:break
            sub=(sub-1)&free
    a,b=score(box[:4]);c,d=score(box[4:])
    return a-d,b-c
def refine(parent,child,x,y,a,h):
    # A complete table of the branch masses is available for this source.
    import escape as E
    assert parent==E.key and child[1]==2
    pair,raw=E.table()
    start=vscore(raw);assert a<=start<=h
    drop=next(i for i in E.holes if L.distance(i)==1)
    matches=set()
    for z in E.dest:
        for b in (0,1):
            on=set(parent[2]);off=set(parent[3]);on.discard(drop);off.discard(drop)
            (on if b else off).add(z)
            t=(parent[0],2,tuple(sorted(on)),tuple(sorted(off)))
            if min(L.orbit(t))!=child:continue
            value=vscore(pair(E.holes.index(drop),z,b))
            assert x<=value<=y
            matches.add(value)
    value,=matches
    assert value!=start
    print('refined difference',*L.bounds(value-start,23),child)
    return 'up' if value>start else 'down'
def collect(high):
    old=obstacles();tot=family();vis={};val={};edges=defaultdict(Counter)
    mom={}
    for line in Path('../second/proof/corner.txt').read_text().splitlines():
        m,*b=map(int,line.split())
        assert m not in mom and len(b)==4 and 0<b[0]<=b[1] and b[2]<=b[3]
        mom[m]=b
    assert len(mom)==23808
    for key,(x,y) in sorted(tot.items()):
        end=paired(key)
        if end not in val:val[end]=checkend(end,mom)
        lo,hi=val[end]
        assert y<lo<=hi<1
        u=encode(key);m,r,q,w=u
        weight=size(u)
        for i in pts(m&O&~(1<<q)):
            for j in C.F:
                for b in (0,1):
                    if b and C.mask(C.N[j])&w:continue
                    z=m^(1<<i)^(1<<j),2,q,(w&~(1<<i))|(b<<j)
                    if not direct(z):continue
                    parent=canon(z)
                    if parent not in vis:vis[parent]=size(z)
                    a,h=high.get(parent,(Q(0),base))
                    test='up' if h<x else 'down' if a>y else 'uncertain'
                    if test=='uncertain':test=refine(parent,key,x,y,a,h)
                    edges[parent][test]+=weight
                    if key in old:edges[parent]['old '+test]+=weight
                    if parent in high:edges[parent]['high '+test]+=weight
    print('pair tests',len(tot),'labels',sum(len(L.orbit(key))for key in tot),'different endpoints',len(val))
    print('least certified second gain',L.bounds(min(val[paired(key)][0]-h for key,(l,h) in tot.items()),17)[0])
    print('parents',len(vis),'labels',sum(vis.values()),'high',len(set(vis)&set(high)),'edges labelled',sorted(sum(edges.values(),Counter()).items()))
    both=set(vis)&set(high)
    joined=set(vis)|set(high)
    print('common classes',len(both),'labels',sum(vis[k] for k in both),'union',len(joined),'labels',sum(vis.values())+sum(size(encode(k)) for k in set(high)-set(vis)))
    print('old parents',sum(any(name.startswith('old ')for name in row)for row in edges.values()),'parents without a strict path',sum('up' not in row for row in edges.values()))
    assert all(z['old down']==z['old uncertain']==0 for z in edges.values())
    for p,z in sorted(edges.items()):
        if z['down'] or z['uncertain']:print('exceptions',p,sorted(z.items()))
    assert len(vis)==14912 and all(z['up']>0 and not z['uncertain'] for z in edges.values())
    print('PASS lifted two-vacancy move')
def verify(last):
    high={canon(u):(l,h) for k in range(20,last+1)for u,(l,h,G,z)in source(k).items()}
    collect(high)
if __name__=='__main__':verify(int(sys.argv[1]))

