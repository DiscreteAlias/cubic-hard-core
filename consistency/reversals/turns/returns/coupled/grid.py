"""Rigorous tangent coefficients with dyadic rounding."""
import sys
from fractions import Fraction as F
M=int(sys.argv[1])
assert M in (16,32)
B=2**(24 if M==16 else 22)
D=2**30
def point(m):
    c=F(2*m+1,2*M)
    # positive exponential partial sum and geometric tail
    t=e=F(1)
    for k in range(1,61):
        t*=c/k
        e+=t
    assert c<F(7,2)
    hi=e+t*c/61/(1-c/62)
    # -log(1-p) for p between 1/(1+hi) and 1/(1+e)
    # sums of lower bounds suffice throughout
    scale=2**90
    p=int(scale/(1+hi))
    tot=0
    term=scale
    for k in range(1,80):
        term=term*p//scale
        tot+=term//k
    for side in (-1,1):
        z=F(side,2*M)
        up=1/(1+e*(1+z))
        lo=1/(1+hi*(1+z))
        low_t=F(tot,scale)-z*(up if z>0 else lo)
        assert low_t>0
        yield -int((-up*D)//1), int(low_t*B)
for m in range(7*M//2):
    for pair in point(m):
        print(*pair)
