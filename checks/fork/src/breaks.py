"""Independent diagonal recount of all four striking events, using a different orientation."""
from cap import *
tests=[((-1,-1,0),(-1,1,0)),((-1,-1,0),(0,1,-1)),((0,-1,-1),(0,-1,1)),((0,-1,-1),(0,1,1))]
def request():
    print(10)
    for i,vs in X.S.law().items():print(i,*(n for z in vs for n in (z.numerator,z.denominator)))
    print(0,0,0,0)
    for j,v in enumerate(tests):
        p=On+v+(L.origin,)
        def diag(g):return sum(sum(g[t])==0 for t in p)
        h=max(L.symmetries,key=diag)
        for s in (0,1):
            print(82,j,s,len(p)+1)
            for t in p:print(*h[t],1)
            print(*h[q],s)
def verify():
    data=read();laws=X.S.law()
    c={i:1/((1+t[0])*(1+t[1])**4) for i,t in laws.items()}
    rows=[tuple(map(int,z.split())) for z in Path('proof/breaks.txt').read_text().splitlines()]
    blank={i:n for t,j,b,i,n in rows if not t}
    assert blank=={i:L.Z[i] for i in L.fields}
    z={(j,s,i):n for t,j,s,i,n in rows if t==82}
    assert len(z)==80 and len(rows)==90
    for j,t in enumerate(tests):
        def score(b):
            p={i:Q(z[j,b,i],L.Z[i]) for i in L.fields}
            return L.dot(L.d,p)/L.dot(L.w,p)
        for i in L.fields:
            h=data[index[canon(t)],1,i]
            assert z[j,1,i]==h and z[j,0,i]==h*(1+c[i])
        val=score(0)-score(1);assert val<0
        size=len(L.orbit((q,1,tuple(sorted(On+t)),())))
        print('case',j,'labels',size,*L.bounds(val,34))
    print('PASS 80 integer branches and ten control counts')
if __name__=='__main__':request() if sys.argv[1]=='request' else verify()

