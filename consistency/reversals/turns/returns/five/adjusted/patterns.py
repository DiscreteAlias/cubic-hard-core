"""Rational tests for a local price on gaps and for two and three event types."""
from fractions import Fraction as F

if not __debug__:
    raise ArithmeticError("enable assertions")


def up(x, n):
    s = 10**40
    v = -(-x.numerator*s//x.denominator)
    y = s
    while n:
        if n & 1:
            y = -(-y*v//s)
        v = -(-v*v//s)
        n //= 2
    return F(y, s)


Q = F(9925, 10000)
g, b, i = F(9992, 10000), F(9980472, 10**7), F(9996, 10000)
z = 1/g
eta, D = F(9738, 10000), F(1620430, 10**6)
eps = F(5, 10**5)
x = max(z**8*Q**7/28, z**501*Q**500)
assert Q < g < i and b < g and x < Q
assert eta*(z**7+x*(D-1/Q))+eps < 1
assert eta*D*z+eps < F(158, 100)
assert 28*up(g, 4164) < 1
print("G rate", g, "penalty 1/28, frequency above 1/4164")

gb = F(3844274, 10**6)
ig = F(158, 100)*F(2567067, 10**6)
bg = F(158, 100)*F(1407255, 10**6)
bi = F(1332141, 10**6)
pb, pi = F(723756, 10**6), F(41, 100)
pair = 28*gb*bg/pb
triple = 28*gb*bi*ig/(pb*pi)
for label, c, u, v, span, n in [
    ("G to B", pair, g, b, 5026, 7250),
    ("B to G", pair, i, g, 14495, 14501),
    ("I to G to B", triple, i, g, 19000, 19000),
]:
    assert u > v and c*up(u, n) < 1 and c*up(v/u, span+1) < 1
    print(label, "within", span, "above 1/"+str(n))
