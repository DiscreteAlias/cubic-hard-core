"""Exact scalar tests for frequency, messages, near-extremal cores and charge."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")

Q = F(9994,10000)
assert Q**6147 < F(1,40) < Q**6146
assert 184319 > 29*6147
assert F(17,659*6147) > F(1,238300)

for s in (F(0), F(7614,59071)):
    p = 4*(1+s)/(30+21*s)
    u = F('0.15')
    assert p >= F('0.13') and (1-p)*(1+u+u*u/2) > 1
for s in (F(0), F(7614,118210)):
    p = (2+s)/(15+10*s)
    assert p >= F('0.13') and (1-p)*(1+u+u*u/2) > 1

for c, weight in ((3,F(3,65)), (5,F(1,39))):
    assert F(65,100)*c*weight < F(1,10)*Q**4
print("Both core comparisons PASS at rewards 3 and 5")
print("Frequency above 1/6147 and positive variation above 29 on the square event")
print("Competing mass above 1/238300 on the signed optimizer")
