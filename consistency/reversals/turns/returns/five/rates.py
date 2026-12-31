"""Rational implications of the five certified pressure tests."""
from fractions import Fraction as Q

if not __debug__:
    raise ArithmeticError("enable assertions")

for a, q, f in [
    (8900, 9925, Q(646, 10000)),
    (8500, 9975, Q(1, 65)),
    (7700, 9925, Q(288, 10000)),
]:
    assert Q(a, 10000)**f.numerator > Q(q, 10000)**f.denominator
    print("base", a, "frequency above", f)
assert Q(11268, 10000)**2 < Q(127, 100)
assert Q(709, 1000)*Q(109, 100)**4 > 1
assert Q(1, 124)+Q(1, 128)+Q(1, 10**4)+Q(1, 2**30) < Q(1, 50)
assert Q(89, 100)+Q(193, 1000)**2+Q(4, 1000)/2 < 1
print("pair frequency below 1/2, mean run length below six")
