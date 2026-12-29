"""Check the residual budget when intersecting a moment interval with its center."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import leaders as L
assert __debug__
def check():
    unit=F(1,1<<53)
    d=F(1,1<<30)
    eta=F(1,1<<33)
    eps=F(1,1<<48)
    count=(1<<19)+6*106+3
    assert count*unit/(1-count*unit)<eta
    assert eta+eps<2*d/14
    assert (1+d)*((1+unit)*(1+2*unit)*(1+3*unit)-1)<eps
    coeff=Path('proof/direct.par').read_text().splitlines()
    law=Path('candidate/weights.txt').read_text().splitlines()
    for i,s in zip(L.fields,coeff,strict=True):
        j,*pair=s.split()
        assert int(j)==i and len(pair)==6
        scale=prod(F(v).denominator**m for v,m in zip(law[i].split()[:5],[6,24,24,24,24],strict=True))
        for k,v in enumerate(pair[:4]):
            c=(L.w if k<2 else L.d)[i]*10**16*F(scale,L.Z[i])
            a=F(float(v));sgn=(-1,1)[k&1]
            y=c+sgn*d*abs(c)
            assert F(1,2**400)<abs(c)<2**100
            assert 0<(a-y)*sgn<abs(y)*4*unit
            assert abs(a)*(1+3*unit)-abs(y)<eps*abs(c)
    print('PASS coefficient and residual bounds',count,'factors',len(coeff),'fields')
if __name__=='__main__':check()
