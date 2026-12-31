"""Rational constants in the return test. No floating point."""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise ArithmeticError("enable assertions")

coeff = [0, 166667, 211786, 229981, 240369, 247088]
for d in range(1, 6):
    a = F(coeff[d], 10**6)
    assert coeff[d] > coeff[d-1]
    t = max(F(1, 2), F(d-a, d+1))
    assert t <= 1
    assert a*(1+t**d) - d*(1-t)*t**d > 0
print("All five degree inequalities PASS")

def root_lower(x):
    return F(isqrt(int(x * 10**20)), 10**10)


for d, c in enumerate([376, 279, 229, 197], 2):
    lo, hi = F(0), F(1, 2)
    for _ in range(45):
        mid = (lo+hi)/2
        if (d+1)*mid < 1+(1-mid)**(d+1):
            lo = mid
        else:
            hi = mid
    a = F(1, 33)
    assert a < lo < hi <= F(1, 2)
    assert (d+1)*lo < 1+(1-lo)**(d+1)
    assert (d+1)*hi >= 1+(1-hi)**(d+1)
    alpha = (root_lower(a)+root_lower(lo))**2 / (2*(1-lo)+4*(lo-a)/3)
    beta = 2*lo/(1-lo)
    kappa = d / ((d-1)/alpha + 1/beta)
    assert F(c, 1000-c) < kappa
print("All four curvature coefficients PASS")

q = F(99929867, 10**8)
C = 510000000
assert 40*F(65, 100)*58 < C*F(3, 10**6)
assert 58**2 > 33*100
assert C*q**40001 < F(1, 3000)
for cutoff, r, b, cost, freq in [
    (12, 9100, 9160, 10**11, 300),
    (15, 9920, 9930, 10**12, 4000),
    (16, 9972, 9976, 10**13, 12500),
]:
    assert F(r, 10000) + F(1, 3000) + F(C, cost) < F(b, 10000)
    assert cost*b**freq < 10000**freq
    print("Cutoff", cutoff, "penalized factor", b, "/ 10000, frequency > 1 /", 5258*freq)
