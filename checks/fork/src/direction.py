"""Resolve exactly the optional restriction that the first-shell pin must be released."""
from rule import *
@lru_cache(None)
def events():
    out=[]
    for k in (25,30):
        for u,(l,h,G,z) in sorted(source(k).items()):
            t=[x for x in z if x[0] in C.F]
            if not t or any(x[4]>0 for x in t):continue
            (a,i,b,c,d,e),=t
            assert b==0 and c
            out.extend((u,(u[0]^(1<<a)^(1<<i),2,u[2],u[3]&~(1<<a))))
    assert len(out)==4 and all(direct(t) and t[1]==2 and t[2] in C.O for t in out)
    return out
def order(k):return [S.rep(q,r,m,w) for m,r,q,w in events()]
def request():L.request(93,(None,None,list(map(decode,events()))))
def other():S.emit(93,order)
def verify():
    S.check(93,order,'first')
    p={(j,b,i):n for i,j,b,n,v in (map(int,s.split())for s in Path('proof/firstcounts93.txt').read_text().splitlines())}
    q={(j,b,i):n for t,j,b,i,n in (map(int,s.split())for s in Path('proof/firstsecond93.txt').read_text().splitlines()) if t==93}
    assert p==q and len(p)==80
    exact={}
    for j,u in enumerate(events()):
        pair=tuple(tuple(p[j,b,i]for i in L.fields)for b in (0,1))
        assert min(map(min,pair))>0
        exact[u]=vscore(pair)
        print('value',j,*L.bounds(exact[u],25),decode(u))
    count=Counter()
    for k in range(20,52):
        for u,(l,h,G,z) in sorted(source(k).items()):
            for tag in ('F','F0'):
                t=[x for x in z if options[tag](*x[:4])]
                if not t:win=False
                elif any(x[4]>0 for x in t):win=True
                else:
                    (a,i,b,c,d,e),=t
                    y=(u[0]^(1<<a)^(1<<i),2,u[2],u[3]&~(1<<a))
                    assert l<=exact[u]<=h and h+d<=exact[y]<=l+e
                    value=exact[y]-exact[u];assert value
                    print(tag,k,'change',*L.bounds(value,22))
                    win=value>0
                count[tag,win]+=1
    print('first-shell release',sorted(count.items()))
    print('PASS first-shell restriction')
if __name__=='__main__':globals()[sys.argv[1]]()

