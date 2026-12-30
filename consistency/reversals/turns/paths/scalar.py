"""Exact scalar consequences for the two-edge certificate."""
from fractions import Fraction as F

if not __debug__:
    raise ArithmeticError("enable assertions")

Q = F(9993, 10000)
c = F(1251, 1250)
assert Q**5268 < F(1, 40) < Q**5267
assert F(997, 1000)*c*c < Q**2
assert 4*sum((-1)**(j+1)*F(1, j*4**j) for j in range(1, 5)) > F(178, 200)
assert 4*F(693148, 10**6) < F(555, 200)
assert (2*F(13,4)+F(3,4))/(32*200**2) < F(600,10**8)
assert (2*F(3,4)+F(13,4))/(32*200**2) < F(400,10**8)
assert (F(13,20)+F(13,1600)+F(13,4))*F(200,199)/(32*200**2) < F(307,10**8)
assert F(184600, 5268) > 35
assert F(3, 49*5268) == F(1, 86044)
print("Cell enclosures and rewards pass. Zero-score frequency exceeds 1/5268.")
