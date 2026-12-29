"""Reconstruct direct grid coefficients from integer normalizers with no numerical packages."""
from sample import rows,fields,Q,Path,ball,o
from math import prod,nextafter,inf
import leaders as L
assert __debug__
Z={}
for s in Path('../a11refit/lattice.txt').read_text().splitlines():
    i,tag,_,n,*v=s.split()
    if tag!='all' or int(i) not in fields:continue
    i=int(i)
    assert i not in Z and len(v)==63 and int(n)==L.Z[i]
    R=int(v[ball.index(o)])
    Z[i]=(int(n)-R,R)
D=1<<30
with Path('work/direct.par').open('w') as out:
    for i in fields:
        w,d=L.w[i],L.d[i]
        a=[Q(x) for x in rows[i].split()[:5]]
        scale=prod(x.denominator**m for x,m in zip(a,[6,24,24,24,24],strict=True))
        v=[]
        for j,c in enumerate([w,w,d,d]):
            up=bool(j%2)
            x=c*10**16*Q(scale,L.Z[i])*Q(D+(1 if (c>0)==up else -1),D)
            z=nextafter(float(x),inf if up else -inf)
            assert (Q(z)>x if up else Q(z)<x) and c!=0
            v.append(z)
        ctrl=[float(Q(r,scale)) for r in Z[i]]
        assert all(abs(Q(x)*scale-n)<Q(n,1<<50) for x,n in zip(ctrl,Z[i]))
        print(i,*v,*ctrl,file=out)
print('PASS integer normalization and directed coefficients')

