"""Independently bound tangent coefficients with squaring and integer square roots."""
from fractions import Fraction as F
from math import isqrt
import sys

if not __debug__:
    raise SystemExit("Enable assertions")
H, N = 1 << 196, 1 << 64
D, B = 1 << 30, 1 << 22
M = int(sys.argv[1]) if len(sys.argv)>1 else 32
assert M in (32,64)


def ceil_div(a, b):
    return -((-a)//b)


def exp_bounds(c):
    # (1+c/N)^N <= exp(c) <= (1-c/N)^(-N)
    h = int(H*c/N)
    assert 0 < h < H and h*N == H*c
    lo = H+h
    hi = ceil_div(H*H, H-h)
    for _ in range(64):
        lo, hi = lo*lo//H, ceil_div(hi*hi, H)
    return F(lo,H), F(hi,H)


def log_bounds(a,b):
    # Given q in [a,b], let r=q^(1/N). Then N*(1-1/r) <= log(q) <= N*(r-1).
    lo,hi = int(a*H), int(b*H)+1
    for _ in range(64):
        lo,hi = isqrt(lo*H), isqrt(hi*H)+1
    return N*(1-F(H,lo)), N*(F(hi,H)-1)


assert exp_bounds(F(89,128))[0] > 2
for m in range(7*M//2):
    a,b = exp_bounds(F(2*m+1,2*M))
    g,h = log_bounds(1+1/b,1+1/a)
    for z in [F(-1,2*M),F(1,2*M)]:
        u,v = 1/(1+(1+z)*b), 1/(1+(1+z)*a)
        w,x = g-max(z*u,z*v), h-min(z*u,z*v)
        p,t = int(D*v)+1, int(B*w)
        assert 0 <= p-1 < D*u <= D*v <= p and 100*p <= D*51
        assert 0 < t <= B*w <= B*x < t+1 < B
        print(p,t)
