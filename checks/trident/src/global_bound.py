"""Verify the fieldwise clipping certificate for all events by exact rational arithmetic."""
from fractions import Fraction as Q
from pathlib import Path
from math import prod
import json
import leaders as L
assert __debug__
def check():
    Z=L.Z
    A=[[Q(x) for x in s.split()[:5]] for s in Path('candidate/weights.txt').read_text().splitlines()]
    E={int(a[0]):Q(int(a[3]),Z[int(a[0])]) for a in map(str.split,Path('../a11refit/lattice.txt').read_text().splitlines()) if a[1]=='empty'}
    T={i:Q(prod((a.numerator+a.denominator)**n for a,n in zip(v,[6,24,24,24,24],strict=True)),Z[i]) for i,v in enumerate(A)}
    assert all(set(d)==set(range(51)) for d in (E,T,Z))
    seen=set()
    for (s,r,k,t),mu in json.load(open('../pkg10/ten/candidate/dual.json')):
        if k!=-1:continue
        assert t==-1 and r==2 and s in (-1,1) and s not in seen
        seen.add(s)
        h=[-s*L.d.get(i,0) for i in range(51)]
        for i,j,m in mu:
            assert m>0
            if all(x<=y for x,y in zip(A[i],A[j])):v=E
            else:
                assert all(x>=y for x,y in zip(A[i],A[j]))
                v=T
            h[i]+=Q(m,10**16)
            h[j]-=Q(m,10**16)*v[i]/v[j]
        assert min(h[i] for i in range(51) if i not in L.w)>=0
        high=max(-h[i]/L.w[i] for i in L.fields)
        print('sign',s,'edges',len(mu),'bound',*L.bounds(high,27))
        assert high < (Q(3568,1000) if s==1 else Q(3901,1000))
    assert len(seen)==2
    print('PASS global range for all window events')
if __name__=='__main__':check()
