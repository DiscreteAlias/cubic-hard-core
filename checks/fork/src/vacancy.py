"""One double-adjacency source whose all-vacancy completions are all worse."""
from rule import *
from outer3 import score
from itertools import combinations
key=((2,1,0),2,((0,-3,0),),((-2,-1,0),(-2,0,0),(-1,-2,0),(-1,-1,0),(-1,0,0),(0,-2,-1),(0,-2,1),(1,2,0),(3,0,0)))
u=encode(key)
neg=next(g for g in C.mov if all(C.V[g[j]]==tuple(-s for s in v) for j,v in enumerate(C.V)))
def gridlist():
    m,r,q,w=turn(u,neg)
    assert m&I==C.flip(C.mask(C.anchors(20)),neg) and direct(u)
    return sorted((m&O|C.mask(t),q,w&O) for t in combinations(pts(O&~m),3))
def grid():
    for y in gridlist():print(*y)
def values():
    out={}
    for y,row in zip(gridlist(),Path('proof/vacgrid.txt').read_text().splitlines(),strict=True):
        m,q,w,*t=map(int,row.split())
        assert y==(m,q,w) and len(t)==8 and direct((m,2,q,w))
        a,b=score(t[:4]);c,d=score(t[4:])
        out[(m,2,q,w)]=a-d,b-c,t
    assert len(out)==4060
    return out
def peaks():
    d=values()
    best=max(a for a,b,z in d.values())
    return [u]+sorted(v for v,(a,b,t) in d.items() if b>=best)
def order(k):return [S.rep(q,r,m,w) for m,r,q,w in peaks()]
def request():L.request(92,(None,None,list(map(decode,peaks()))))
def other():S.emit(92,order)
def verify():
    S.check(92,order,'plain')
    p={(j,b,i):n for i,j,b,n,v in (map(int,s.split()) for s in Path('proof/plaincounts92.txt').read_text().splitlines())}
    q={(j,b,i):n for t,j,b,i,n in (map(int,s.split()) for s in Path('proof/plainsecond92.txt').read_text().splitlines()) if t==92}
    assert p==q and len(p)==20*len(peaks())
    d=values()
    ex={}
    for j,y in enumerate(peaks()):
        pair=tuple(tuple(p[j,b,i]for i in L.fields)for b in (0,1))
        assert min(map(min,pair))>0
        v=vscore(pair)
        if j==0:
            l,h,G,z=source(20)[u]
            assert l<=v<=h and min((x for a,i,b,c,x,t in z if x>0),default=0)>0
            print('source',decode(y),*L.bounds(v,28))
            start=v
        else:
            l,h,w=d[y]
            assert l<=v<=h
            for b in (0,1):
                probs={i:Q(p[j,b,i],L.Z[i])for i in L.fields}
                for coef,k in ((L.w,0),(L.d,2)):
                    assert w[4*b+k]<=10**16*L.dot(coef,probs)<=w[4*b+k+1]
            ex[y]=v
            full=turn(y,neg)
            print('candidate',j,'added vacancies',L.pts(full[0]&~u[0]),*L.bounds(v,28))
    hi=max(ex.values())
    assert max(b for v,(a,b,w) in d.items() if v not in ex)<hi<start
    print('all-vacancy deficit',*L.bounds(start-hi,22),'ties',sum(s==hi for s in ex.values()))
    print('PASS vacancy obstruction',len(d))
if __name__=='__main__':globals()[sys.argv[1]]()

