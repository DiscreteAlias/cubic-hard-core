"""Outward rounding of the single grid used by the integer checker."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("assertions required")


def exp_bounds(x):
    assert 0 <= x <= 4
    a = sum(x**j / factorial(j) for j in range(37))
    return a, a + 2*x**37/factorial(37)


def series(z):
    return 2*sum(z**j / j for j in range(1, 32, 2))


if __name__ == "__main__":
    # exp(3.47)>32 ensures coverage of every nonroot odds recursion.
    assert exp_bounds(F('3.47'))[0] > 32
    scale = 10**8
    for j in range(695):
        lo, hi = exp_bounds(F(j, 200))
        # p = 1/(1+exp(s)), t = 2 atanh(1/(1+2 exp(s))).
        pu = int(scale/(1+lo)) + 1
        z0, z1 = 1/(1+2*hi), 1/(1+2*lo)
        tl = int(scale*series(z0))
        assert 0 <= z0 <= z1 <= F(1, 3)
        assert scale*(series(z1)+3*z1**33) < tl + 2
        print(pu, tl)
