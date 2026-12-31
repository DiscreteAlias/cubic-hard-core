"""Rational implications for the stationary distribution of run lengths."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("enable assertions")

R = Q(79836, 10**5)
assert 25*Q(33, 2) < 21**2
assert 7*21*132 < 27**3
assert Q(1077, 1000)**3 * R < 1
assert 27 * R**100 * 12000000 < 2*Q(288, 10000)
assert Q(709, 1000)**50 * Q(109, 100)**199 > Q(9999, 10000)**498
print("mean < 5.98, moment base 1.077, probability of 301 or more < 1/12000000")
