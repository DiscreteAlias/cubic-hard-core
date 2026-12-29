"""Rational proof of the scalar implication for the 1/2000 mesh."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def series(x, n):
    return sum(x**k/factorial(k) for k in range(n+1))


def log_upper(z):
    """Upper bound on max(0, log z) for positive rational z."""
    assert z > 0
    if z <= 1:
        return F(0)
    if z > 2:
        return log_upper(F(2)) + log_upper(z/2)
    t = (z-1)/(z+1)
    assert 0 <= t <= F(1, 3)
    return 2*(sum(t**i/i for i in range(1, 12, 2)) + t**13/(13*(1-t*t)))


def proof():
    L, U, V = map(F, ['.9784', '.97855', '.9785564'])
    J, first, end = 2000, 63, 1366
    h, d, alpha = F(1, J), F('3.74'), F('13.58')
    assert U*(1+U)**5 > L*(1+V)**5
    odds = U/(1+V)**5
    assert V < U*(1+odds)
    x = first*h
    assert series(x, 19) + 2*x**20/factorial(20) < 1+odds
    assert 1+U < series(end*h, 19)
    slack = []
    for j in range(first, end):
        x, y = j*h, (j+1)*h
        # Even/odd alternating sums and the positive series for e^x.
        a, b = 1-series(-x, 12), 1-series(-y, 13)
        assert F('.029') < a < b < F(1, 2)
        q = log_upper(V/(series(x, 12)-1))
        curvature = (1-a)*min(max(21, 20+d*(q+1/a)), (4+d*(1+h))/a)
        residual = 1 + 10**6*(180-curvature)*h*h/8
        residual -= 10**6*d*b*(V-U)/U
        residual += alpha*(x-b*q)
        assert residual > F(13, 1000), (j, residual)
        slack.append((residual, j))
    value, index = min(slack)
    print(f"PASS {len(slack)} cells, worst j={index}, "
          f"lower slack in 10^-15 units {int(value*10**9)}")


if __name__ == "__main__":
    proof()
