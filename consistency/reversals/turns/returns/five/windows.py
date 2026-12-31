"""Rational checks for completed runs and returns to five-child pairs."""
from fractions import Fraction as F

if not __debug__:
    raise ArithmeticError("enable assertions")

u, v = F(77, 100), F(709, 1000)
b = F(109, 100)
x, y = F(9925, 10000), F(9999, 10000)
for K, h, d, penalty, rate, gap in [
    (5, 323, 324, 709179, 9998771, 2800),
    (6, 601, 801, 723756, 9980472, 166),
    (7, 80, 133, 732701, 9969446, 102),
    (8, 126, 251, 738729, 9962079, 80),
]:
    m = K-1
    delta, q = F(penalty, 10**6), F(rate, 10**7)
    assert 0 < h < d
    assert u**(d-h) * (v*b**m)**h >= 1
    assert delta**d * b**(m*h) <= 1
    assert x**(d-h) * y**h <= q**d
    assert q**gap < delta
    print("K", K, "penalty", delta, "rate", q, "frequency above", F(1, gap))

def check(q, delta, first, n, target, tail, spread=1):
    assert n >= first > 0 and 0 < target < 1
    assert q**(n+1) < tail*delta
    bound = target*(1-q**(n+1-first)) + spread*q**(n+1)/delta
    assert bound < 1
    print("spread", spread, "through", n, "target", target, "tail below", tail,
          "result below", int(10**8*bound)+1, "in hundred-millionths")

check(x, F(89, 100), 1, 500, F(9972, 10000), F(26, 1000))
check(x, F(89, 100), 1, 800, F(9997, 10000), F(28, 10000))
check(F(9962079, 10**7), F(738729, 10**6), 3, 1000,
      F(9921, 10000), F(302, 10000))
check(x, F(89, 100), 1, 800, F(997, 1000), F(28, 10000), 2)
