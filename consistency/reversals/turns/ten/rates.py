"""Rational rates for the nine-path exemption and the frequency conclusion."""
from fractions import Fraction as F

if not __debug__:
    raise ArithmeticError("use assertions")

B = 10**8
Q = F(999940, 10**6)
rho = F(999850, 10**6)
H = F(645744, 10**6)
assert F(64574371, B) < H
d = F(1, 200)
M = F(13, 4)
cut = F(47, 200)
factor = B*d*d/(8*(1-d))*((1+1/(1+d/2))/2)**2
A = (1+d/4)*H
D = (1+d/4)*d*M + Q*F(9, 8)
assert 0 < cut < F(1, 2) and D > 0 and D-A-2*D*cut < 0
loss = max(factor*cut*(1-cut)*(H+M*d*cut+M), factor*(1-cut)*(A+D*cut))
assert loss < F(21963, 100)
assert loss+135*H < 307
q = Q-F(135, B)
assert q == F(99993865, B)
c = F(10000136, 10**7)
assert rho*c*c < q*q
assert 40*q.numerator**60127 < q.denominator**60127
assert 40*q.numerator**60126 > q.denominator**60126
print("One-step loss below 219.63 units, rate", q, "exemption reward", c)
print("At zero score the ten-path event has frequency above 1/60127")

# A separate short-return weight for E_{10,6}.
assert max(45952488, 53844264) < 54000000
assert 1 < 54*F(45782, 10**6)
assert 40*54*F(45782, 10**6) < 99
assert 99*q.numerator**230001*10**6 < 74*q.denominator**230001
assert F(9963+36, 10000)+F(74, 10**6) < 1
r = F(99658194, 10**8)
b = 350500
assert F(9963, 10000)+max(99*q**30/b, F(74, 10**6)) < r
assert b*r**3729 < 1
print("Discounted factor 99, tail below 0.000074, gap fraction above 1/3729")
