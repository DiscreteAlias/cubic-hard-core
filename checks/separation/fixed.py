"""Two obstructions at the fixed positive weights. Exact rational arithmetic throughout."""
from events import *
P=[Q(raw[i].split()[5]) for i in I]
assert min(P)>0 and sum(P)==1
def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))
def interval(x,n=24):
    y=int(x*10**n//1)
    def word(k):return ('-' if k<0 else '')+str(abs(k)//10**n)+'.'+str(abs(k)%10**n).zfill(n)
    return word(y),word(y+1)
def odds(A,B):
    a=dot(P,A);b=dot(P,B)
    r=[x/a-y/b for x,y in zip(A,B)]
    assert dot(P,r)==0
    return r
def solve(M):
    for j,r in enumerate(M):
        z=next(i for i in range(j,len(M)) if M[i][j])
        M[j],M[z]=M[z],M[j]
        M[j]=[x/M[j][j] for x in M[j]]
        for k in range(len(M)):
            if k!=j:M[k]=[x-M[k][j]*v for x,v in zip(M[k],M[j])]
    return [r[-1] for r in M]
def check():
    rows=json.loads((base/'nine.json').read_text())
    F=[odds(*gate(t)) for t in rows]
    assert len(F)==9
    r=odds(*root())
    m=solve([[z[j] for z in F]+[-r[j]] for j in range(9)])
    assert min(m)>0
    assert all(r[j]+dot(m,[z[j] for z in F])==0 for j in range(10))
    print('identity for the negative of the root functional')
    for j,c in enumerate(m):print('coefficient',j,*interval(c,16))
    print('PASS nine independent lower bounds force zero root response if the root is nonnegative')
def correlation():
    # Two independent vacancy switches and the remaining fixed third-shell sites.
    a=(4,0,0);b=(0,2,2);x=(3,0,0);y=(0,2,1);z=(0,1,2)
    assert not post[a]&post[b]
    X2=layer(2)
    masses=[]
    for s,t in product((0,1),repeat=2):
        V={z}|({x} if s else set())|({y} if t else set())
        U=opened(V)
        assert U==(({a} if s else set())|({b} if t else set()))
        assert all(any(adjacent(v,h) for v in X-V) for h in X2)
        masses.append(65*dot(P,summed(frozenset(),U)))
    a0,a1,b0,b1=masses
    print('cross ratio',*interval(a0*b1/(a1*b0),28))
    assert a0*b1<a1*b0
    for i in I:
        pa=prod(1/(1+law[i][shape(h)]) for h in post[a])
        pb=prod(1/(1+law[i][shape(h)]) for h in post[b])
        assert (pa==Q(1,32) and pb>Q(1,4)) if i not in (4,7,37) else (pa>Q(1,32) and pb==Q(1,4))
    print('PASS negative determinant and strict cross-group sign')
if __name__=='__main__':correlation();check()

