"""Strict comparisons for the isolated vertex and alternating event bounds."""
from fractions import Fraction as F

if not __debug__:
    raise ArithmeticError("enable assertions")

i = F(9996, 10000)
b = F(9980472, 10**7)
c = F(2689369, 10**6)*F(1332141, 10**6)/(F(41, 100)*F(723756, 10**6))
assert i**2229 < F(41, 100)
assert c*i**6227 < 1
assert (i/b)**1603 > c
u = F(9998, 10000)
assert c*u**12454 < 1
assert (u/i)**12452 > c
print("isolated above 1/2229")
print("I to B within 1602 above 1/6227")
print("B to I within 12451 above 1/12454")
