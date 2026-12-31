"""Rational bounds for the walk, the inverse estimate and the physical comparison."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("enable assertions")

B = 2**58
e = F(1, 10**9)
u = 1+598*e
v = 1+595*e
x = F(140, B)
# |log(1+t)| <= |t|/(1-|t|)
err = x/(1-x)
assert err < e*e*1000
assert 11*u**10/(1-u**11+F(15,10000)) < 7500
assert u**11 < 1+F(15,10000)
# 25 switches to the weighted norm. The logistic function is 1/4 Lipschitz.
assert 7500*25*err < e/2
delta = (5*e+40*err)/(1-5*e)
assert delta < 6*e
assert 7500*6*e*u < F(1,1000)
assert v*(1-6*e)>1+588*e
assert u*(1+6*e)<1+F(1,10**6)
assert (1-F(14,1000))*(1+F(1,10**6))**34<1
d = 588*e
assert d-d*d/2 > F(15,1000)*F(39,10**6)
assert F(5,2**31)>2*e
c = F(997443,10**6)
assert 1-c+(1-c)**2/2 > F(256,100000)
assert c*c < F(9949,10000)
assert F(1,2)-F(32768,68705) > F(23,1000)
assert F(33,2)*12001**3+217000 < 3*10**13
assert 40*F(99929867,10**8)**6000 < 1
print("Reference, inverse, walk growth and stationary gain constants PASS")
