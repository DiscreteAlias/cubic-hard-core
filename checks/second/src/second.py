"""Select survivors a second way and compare both ten-dimensional count vectors."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import product,permutations
from collections import Counter
import sys
assert __debug__
o=(0,0,0)
def norm(x):return sum(map(abs,x))
V=[p for p in product(range(-3,4),repeat=3) if 0<norm(p)<=3]+[o]
def points(m):return sorted(V[i] for i in range(63) if m>>i&1)
mov=[]
for p in permutations(range(3)):
    for s in product([-1,1],repeat=3):
        mov.append([V.index(tuple(s[i]*v[p[i]] for i in range(3))) for v in V])
def rep(q,r,m,w):
    def a(x,h):return sum(1<<h[i] for i in range(62) if x>>i&1)
    # Place a diagonal anchor on the central plane, whenever possible.
    def pref(u):
        score=any(norm(t)==2 and sum(t)==0 for t in points(u[2]))
        return (not score,u)
    return min(((h[q],r,a(m,h),a(w,h)) for h in mov),key=pref)
def events(k):
    a=[]
    for s in Path('proof/sweep%d.log'%k).read_text().splitlines():
        z=s.split()
        if z[0]=='retain':a.append((float.fromhex(z[5]),float.fromhex(z[6]),*map(int,z[1:5])))
    bound=max(r[0] for r in a)
    assert bound>0.98
    return sorted({rep(q,r,m,w) for l,h,m,r,q,w in a if h>=bound})
def law():
    return {i:[Q(t) for t in s.split()[:5]] for i,s in enumerate(Path('candidate/weights.txt').read_text().splitlines()) if Q(s.split()[5])}
def emit(k,select=events):
    c=law()
    print(len(c))
    for i,row in c.items():print(i,*(x for q in row for x in (q.numerator,q.denominator)))
    print(0,0,0,0)
    for j,(q,r,m,w) in enumerate(select(k)):
        for b in range(2):
            pins={V[t]:w>>t&1 for t in range(62) if m>>t&1}
            pins[V[q]]=b
            if r<2:pins[o]=r
            print(k,j,b,len(pins))
            for site,bit in sorted(pins.items()):print(*site,bit)
def check(k,select=events,prefix=""):
    ids=list(law());assert len(ids)==10
    rows=[tuple(map(int,z.split())) for z in Path(f'proof/{prefix}second{k}.txt').read_text().splitlines()]
    counts={(j,b,i):v for t,j,b,i,v in rows if t==k}
    raw=[tuple(map(int,z.split())) for z in Path(f'proof/{prefix}counts{k}.txt').read_text().splitlines()]
    prim={(j,b,i):v for i,j,b,v,r in raw}
    n=len(select(k))
    assert len(rows)==len(counts)+10 and len(counts)==len(prim)==len(raw)==n*20
    ref={int(z[0]):int(z[3]) for z in map(str.split,Path('../a11refit/lattice.txt').read_text().splitlines()) if z[1]=='all'}
    assert {i:v for t,j,b,i,v in rows if t==0}=={i:ref[i] for i in ids}
    def groups(data):return Counter(tuple(data[j,b,i] for b in (0,1) for i in ids) for j in range(n))
    assert groups(counts)==groups(prim)
    print('PASS independent integer cross-check',k,'classes',n,'branch totals',n*20,'controls',len(ids))
if __name__=='__main__':
    {'request':emit,'verify':check}[sys.argv[1]](int(sys.argv[2]))
