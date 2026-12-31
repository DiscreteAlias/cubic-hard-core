"""Rational side conditions for the curvature and 16-step estimates."""

from fractions import Fraction as Q


def require(test):
    if not test:
        raise ArithmeticError('rational side condition failed')


for d, (A, C, L) in enumerate(zip(
        (0, 166667, 211786, 229981, 240369, 247088),
        (0, 0, 376, 279, 229, 197),
        (0, 0, 40392, 30749, 24807, 20784))):
    if d == 0:
        continue
    A, c, l = Q(A, 10**6), Q(C, 1000), Q(L, 10**5)
    # Minimum of A(1+t**d)-d(1-t)t**d on [1/2,1].
    t = max(Q(1, 2), (d - A)/(d + 1))
    require(t <= 1 and A * (1 + t**d) > d * (1 - t) * t**d)
    if d == 1:
        continue
    # l is a strict lower bound for the mean-case optimum s.
    e = Q(1, 33)
    require(e < l < Q(1, 2) and (d+1)*l < 1 + (1-l)**(d+1))
    D = d*(1-c)/c - (1-l)/(2*l)
    J = (d-1)*(2*(1-l) + 4*(l-e)/3) - D*(l+e)
    # D > 0 and J < 2D sqrt(l e), with no rounded radicals.
    require(D > 0 and J > 0 and J**2 < 4*D**2*l*e)
print('exact degree and curvature checks passed')

require(Q(994263, 10**6) < Q(9972, 10000)**2 < 1)
require(Q(1045162, 10**6) > Q(104, 100))
require(Q(1,58)**2 <= Q(1,33)*Q(1,100))
# These implications also require the independently established five-site
# estimates q, U_min, U_max and the strict frequency e > 1/5258.
C, b, a = 510000000, 10**13, 12500
require(40*Q(65,100)*58 / Q(3,10**6) < C)
require(C*3000*99929867**40001 < 10**(8*40001))
require(Q(9972,10000)+Q(1,3000)+Q(C,b) < Q(9976,10000))
require(b*9976**a < 10000**a)
require(5258*a == 65725000)
print('conditional 17 through 40000 checks passed')
