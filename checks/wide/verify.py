"""Check the 51-field result with exact integer errors. Decimal proposes an inverse only."""
from columns import *
from decimal import Decimal,localcontext
from hashlib import sha256
w=[Q(x.split()[5]) for x in raw]
assert min(w)==0 and sum(w)==1 and w[0]>0
assert sha256((base/'fields.txt').read_bytes()).hexdigest()=='ad903329aa2b856363143dd9353a4fa86f7bc8a11b03dc4fac23be6203431562'
rows=json.loads((base/'rows.json').read_text())
assert len(rows)==50 and sum(r['type']=='gate' for r in rows)==49
def divide(x):
    assert len(x)==51 and min(x)>0
    p=sum(u*v for u,v in zip(w,x))
    return [a/p for a in x]
def bracket(x,n=20):
    i=x*10**n//1
    def s(i):return ('-' if i<0 else '')+str(abs(i)//10**n)+'.'+str(abs(i)%10**n).zfill(n)
    return s(i),s(i+1)
def invert(M,D):
    n=len(M)
    with localcontext() as ctx:
        ctx.prec=100
        a=[[Decimal(x.numerator)/Decimal(x.denominator) for x in v]+[Decimal(int(i==j)) for j in range(n)] for i,v in enumerate(M)]
        for j in range(n):
            k=max(range(j,n),key=lambda k:abs(a[k][j]))
            a[k],a[j]=a[j],a[k]
            a[j]=[x/a[j][j] for x in a[j]]
            for k in range(n):
                if k!=j:a[k]=[x-y*a[k][j] for x,y in zip(a[k],a[j])]
        return [[int(x*D) for x in y[n:]] for y in a]
def checkdual():
    # The last row is the root. Make the total signed mass zero by subtracting a multiple of P.
    a,b=map(list,zip(*[(divide(x),divide(y)) for x,y in [*map(cols,rows),root()]]))
    F=[[u-v-x[0]+y[0] for u,v in zip(x[1:],y[1:])] for x,y in zip(a,b)]
    D=10**63
    G=invert(F[:-1],D)
    # Integer numerators with denominator D^2. Every entry of the first factor
    # is replaced by its floor at scale D, and G/D is used exactly.
    def GI(x):
        u=[(z*D)//1 for z in x]
        return [sum(i*j for i,j in zip(u,v)) for v in zip(*G)]
    err=sum(abs(e) for v in G for e in v)
    e=Q(err+max(sum(abs(u-D**2*(i==j)) for j,u in enumerate(GI(x))) for i,x in enumerate(F[:-1])),D**2)
    assert e<Q(1,10**45)
    co=GI(F[-1])
    pos=Q(sum(max(0,z) for z in co)+err,D**2)
    tot=Q(sum(abs(z) for z in co)+err,D**2)
    # The row of exact coefficients is c=(r G)(F G)^(-1).
    # Enclose it as a vector about co/D^2 in the 1-norm.
    rem=tot*e/(1-e)+Q(err,D**2)
    plus=pos+tot*e/(1-e)
    assert rem<Q(1,10**40)
    assert all(t['sign'] in (1,-1) and Q(y*t['sign'],D**2)>rem for t,y in zip(rows,co))
    print('tests',len(rows),'gates',len(rows)-1,'max other pins',max(37+len(t['switches']) for t in rows if t['type']=='gate'))
    print('rank 50, norm residual below 10^-45')
    print('exact identity, coefficient vector error in 1-norm below 10^-40')
    print('positive sum at most',bracket(plus,25)[1],'absolute sum at most',bracket(tot/(1-e))[1])
    if not robust:
        assert plus<Q(899029,10**6)
        print('fixed branch masses, root strictly below',bracket(plus,24)[1])
        return
    # S on branch B is bounded by the number of prescribed sites
    # of either sign, allowing at most 1/2 for each vacancy on shell 3.
    def extent(t):
        if t['type']=='free':return 1
        s,k=[frozenset(map(tuple,t[x])) for x in ('switches','background')]
        n=len(vac(s|k))
        return max(39-n,Q(n,2)+len(s)-1)
    z=[extent(t) for t in rows]
    cost=sum(Q(x)*abs(y) for x,y in zip(z,co))/D**2
    cost+=max(z)*rem
    h=Q(3,1000)
    top=((1+h)*plus+2*h*cost)/(1-h)
    print('score envelope, weighted sum strictly below',bracket(cost,22)[1])
    print('relative changes at most',h,'root strictly below',bracket(top,24)[1])
    assert top<Q(994126,10**6)
    for h0 in (0,h):
        delta=1-h0-((1+h0)*plus+2*h0*cost)
        dist=delta/(1+tot/(1-e))
        print('relative radius',h0,'defect above',bracket(delta)[0],'distance lower bound',bracket(dist)[0])
        assert dist>(Q(4177,10**5) if not h0 else Q(259,10**5))
if __name__=='__main__':
    check()
    for robust in [False,True]:
        rows=json.loads((base/('robust.json' if robust else 'rows.json')).read_text())
        assert len(rows)==50 and sum(t['type']=='gate' for t in rows)==49
        checkdual()
    print('PASS both obstructions with the full 51-dimensional dictionary')
