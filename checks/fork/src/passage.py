"""Strict increasing paths via one and two releases, with exact terminal counts."""
from rule import *
def records(k):
    a=[]
    for row in Path(f'proof/stations{k}.txt').read_text().splitlines():
        m,q,w=map(int,row.split())
        assert q in C.O and m&O==m and direct((m,2,q,w))
        a.append((m,2,q,w))
    return a
def order(k):return [S.rep(q,r,m,w) for m,r,q,w in records(k)]
def request(k):L.request(k,(None,None,list(map(decode,records(k)))))
def other(k):S.emit(k,order)
def read(k):
    S.check(k,order,'path')
    p={}
    for line in Path(f'proof/pathcounts{k}.txt').read_text().splitlines():
        i,j,b,n,t=map(int,line.split())
        assert i in L.fields and b in (0,1) and 0<=t<=n<=L.Z[i] and n>0
        p[j,b,i]=n
    d={(j,b,i):n for t,j,b,i,n in (map(int,s.split()) for s in Path(f'proof/pathsecond{k}.txt').read_text().splitlines()) if t==k}
    assert p==d and len(p)==20*len(records(k))
    for j,end in enumerate(records(k)):
        pair=tuple(tuple(p[j,b,i] for i in L.fields)for b in (0,1))
        v=vscore(pair)
        assert goal<v<1
        print('terminal',k,j,*L.bounds(v,26),decode(end))
        yield end,v
def dot(i,j):return sum(a*b for a,b in zip(C.V[i],C.V[j]))
def stations(emit=True):
    ends={}
    for f in sorted(Path('proof').glob('stations*.txt')):
        k=int(f.stem[8:])
        for e,v in read(k):
            m,r,q,w=e
            tips=list(pts(w^(1<<q)))
            assert len(tips)==2 and set(tips)<=TIPS
            assert dot(*tips)==0 and all(dot(x,q)<0 for x in tips)
            assert e not in ends
            ends[e]=v
    return ends
def possibilities(u,l,h,z,ends):
    # Work in the frame of each recorded target. Preserve every old outer spin.
    m,r,q,w=u
    assert r==2 and q in C.O and l>base
    for g in C.mov:
        y=g[q]
        ms=C.flip(m&O,g);ws=C.flip(w&O,g)
        for j,((mt,rt,qt,wt),v) in enumerate(ends.items()):
            if y!=qt or mt&ms!=ms or wt&ms!=ws:continue
            tips=list(pts(wt^(1<<qt)))
            vac=(mt^wt)&~ms
            assert (mt^ms).bit_count()==3 and 0<=(wt^ws).bit_count()<=1
            if any(not any(dot(i,t)==6 for t in tips) for i in pts(vac)):continue
            for a,i,b,clean,d,e in z:
                if b or not (vac>>g[i]&1) or not clean or d<=0 or v<=e+l:continue
                assert m>>a&1 and a in C.B|C.F and i in C.O and not (m>>i&1)
                mid=m^(1<<a)^(1<<i),2,q,w&~(1<<a)
                assert direct(mid) and (mid[0]&I).bit_count()==2
                assert (mt^C.flip(mid[0]&O,g)).bit_count()==2
                yield min(d,v-l-e),v,j,C.mov.index(g),a,i,h+d,l+e
def study(last,ends):
    missing=[];rows=[];histo=Counter();shapes=Counter()
    for k in range(20,last+1):
        for u,(l,h,G,z) in sorted(source(k).items()):
            options=list(possibilities(u,l,h,z,ends))
            if not options:
                print('missing',k,decode(u));missing.append((k,u));continue
            gain,v,j,g,a,i,ml,mh=max(options)
            rows.append((gain,v,size(u),len(G),j))
            assert h<ml<=mh<v
            histo[(u[3]&O).bit_count()-1]+=1
            shapes[shape(u)]+=1
            print('source',k,*u,'map',g,'release',a,'fill',i,'terminal',j,'middle',L.bounds(ml,15)[0],L.bounds(mh,15)[1],'gain at least',L.bounds(gain,17)[0])
    print('types',sorted(shapes.items()))
    print('routes',len(rows),'labels',sum(t[2] for t in rows),'frames',sum(t[3] for t in rows),'stations',len(set(t[4] for t in rows)),'outer occupations in source',sorted(histo.items()),'missing',len(missing))
    if rows:print('least certified step',L.bounds(min(t[0] for t in rows),18)[0],'lowest terminal used',L.bounds(min(t[1] for t in rows),20)[0])
    return missing,rows
def reach(last,ends):
    tip=((2,1,0),2,((-3,0,0),(0,-3,0)),((-2,-1,0),(-2,0,-1),(-2,0,1),(-1,-2,0),(0,-2,-1),(0,-2,1),(1,2,0),(3,0,0)))
    y,=[e for e in ends if tip in L.orbit(decode(e))]
    v=ends[y]
    assert Q(".999752245136690423280429")<v<Q(".999752245136690423280430")
    mt,_,qt,wt=y
    tally=Counter()
    for k in range(20,last+1):
        for u,(l,h,G,z) in sorted(source(k).items()):
            m,r,q,w=u
            possible=False;first=set()
            for g in C.mov:
                if g[q]!=qt:continue
                ms=C.flip(m&O,g)
                if mt&ms!=ms or wt&ms!=C.flip(w&O,g):continue
                possible=True
                for a,i,b,clean,d,e in z:
                    if not clean or d<=0 or v<=e+l:continue
                    if not(mt>>g[i]&1) or wt>>g[i]&1!=b:continue
                    assert m>>a&1 and a in C.B|C.F and i in C.O and not (m>>i&1)
                    assert direct((m^(1<<a)^(1<<i),2,q,(w&~(1<<a))|(b<<i)))
                    first.add(b)
            if possible:
                tally['compatible']+=1;tally['labels']+=size(u)
                if first:tally['reach']+=1
                if 0 in first:tally['with certified initial vacancy']+=1
    print('T1',sorted(tally.items()),*L.bounds(v,26))
    assert tally['reach']==tally['compatible']
def verify(last):
    ends=stations();missing,rows=study(last,ends)
    assert not missing and rows
    assert len(ends)==len(set(map(canon,ends)))
    assert min(r[0] for r in rows)>Q(1,1000) and min(r[1] for r in rows)>Q(985,1000)
    reach(last,ends)
    print('PASS strictly increasing paths through',last)
if __name__=='__main__':globals()[sys.argv[1]](int(sys.argv[2]))

