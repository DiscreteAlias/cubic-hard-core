"""A one-pin test and a four-pin test without any solver."""
from fixed import *
import sys
x=(3,0,0);y=(4,0,0)
E=((2,1,0),(2,-1,0),(2,0,1),(2,0,-1))
sets=[E[:1],E[:2],(E[0],E[2]),E[:3]]
def ask(t):
    if t=='tip':
        print(10)
        for i in I:print(i,*(n for a in raw[i].split()[:5] for n in (Q(a).numerator,Q(a).denominator)))
        print(0,0,0,0)
        for b in (0,1):
            print(80,0,b,5)
            for u,s in sorted([(h,1) for h in E]+[(x,b)]):print(*u,s)
        return
    for l in raw:print(*(n for a in l.split()[:5] for n in (Q(a).numerator,Q(a).denominator)))
    if t=='gate':
        for b in (0,1):
            print(0,b,0,5,10)
            for h in E:print(*h,1)
            print(*y,b)
            print(*I)
    else:
        assert t=='blockers'
        for j,s in enumerate(sets):
            print(j,1,1,len(s),len(I))
            for u in s:print(*u,1)
            print(*I)
def signed():
    r=root()[0];p=dot(P,r)
    d=[None if raw[i].split()[6]=='*' else Q(raw[i].split()[6]) for i in I]
    a,b=[j for j,v in enumerate(d) if v is None]
    v=[i if i is not None else Q(0) for i in d]
    rest=p-sum(v)
    d[a]=(p-dot(r,v)-r[b]*rest)/(r[a]-r[b])
    d[b]=rest-d[a]
    assert sum(d)==p==dot(r,d)
    return d
def check():
    D=signed()
    def nbr(s):
        return {h for h in set(W)|A if adjacent(h,x) and not any(adjacent(h,t) for t in s)}
    assert nbr(E)=={y}
    def vals(f):
        m=[Q(f(i),Z[i]) for i in I]
        p=dot(P,m);return p,dot(D,m)/p
    def numbers(f):return [list(map(int,l.split())) for l in (base/f).read_text().splitlines()]
    a={(i,b):(n,m) for i,j,b,n,m in numbers('leaf_gate.txt') if j==0}
    z={(i,b):n for k,j,b,i,n in numbers('leaf_tip.txt') if k==80}
    assert {i:n for k,j,b,i,n in numbers('leaf_tip.txt') if k==0}==Z
    assert len(a)==len(z)==20
    for i in I:
        assert 0<z[i,1]<z[i,0]<Z[i]
        assert a[i,0][0]==2*z[i,1] and a[i,1][0]==z[i,0]-z[i,1]
    for r in [2,0,1]:
        def gateval(i,b):
            n,t=a[i,b];return [n-t,t,n][r]
        assert all(gateval(i,0)%2==0 for i in I)
        p0,s0=vals(lambda i:gateval(i,0)//2+gateval(i,1))
        p1,s1=vals(lambda i:gateval(i,0)//2)
        g0,v0=vals(lambda i:gateval(i,0));g1,v1=vals(lambda i:gateval(i,1))
        assert 0<p1<p0 and g0==2*p1 and g1==p0-p1 and v0==s1
        assert v1-v0==(s0-s1)*p0/(p0-p1)>1
        print('root',r,'tip',*interval(s0-s1),'cap',*interval((p0-p1)/p0),'gate',*interval(v1-v0))
    rows={(j,i):(n,ms) for i,j,b,n,*ms in numbers('blockers.txt') if b==1}
    assert len(rows)==40
    for j,s in enumerate(sets):
        k=len(nbr(s));assert k==5-len(s)
        for i in I:
            n,ms=rows[j,i]
            assert len(ms)==63 and 0<=min(ms)<=max(ms)<=n<=Z[i]
            assert all(ms[W.index(h)]==n for h in s)
        p1,s1=vals(lambda i:rows[j,i][1][W.index(x)])
        p0,s0=vals(lambda i:rows[j,i][0]-rows[j,i][1][W.index(x)])
        r=s0-s1;assert 0<r<1 and (1-r/k)**k<p1/p0<1
        t=10**28
        l=0;h=k*t
        while h-l>1:
            m=(l+h)//2
            if (1-Q(m,k*t))**k>=p1/p0:l=m
            else:h=m
        assert 0<l<h and (1-Q(l,k*t))**k>=p1/p0>(1-Q(h,k*t))**k
        print('blockers',j,'response',*interval(r),'capacity at most',interval(Q(h,t))[1],'factor above',interval(r*t/h)[0])
    print('PASS leaf projection and four multi-neighbor inequalities')
if __name__=='__main__':
    if len(sys.argv)>1:ask(sys.argv[1])
    else:check()

