"""Check the weighted inverse and the smaller enclosure using rational arithmetic."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("assertions must be enabled")

u = 1 + F(598, 10**9)
r = F(1, 10**11)
eps = F(7, 2**58-7)
gamma = 1 - u**11 + F(15, 10000)
assert gamma > 0 and 11*u**10/gamma < 7500
assert 7500*25*eps < r/2
for radius in (r, 100*r):
    distortion = (5*radius + 40*eps)/(1 - 5*radius)
    assert 7500*u*distortion < F(1, 1000)
print("inverse bound and nested balls verified")
