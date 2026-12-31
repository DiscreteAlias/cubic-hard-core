"""Exact cuts, tilted gap bounds and occupation grid checks."""
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise ArithmeticError("enable assertions")


def exp_bounds(x):
    term = total = F(1)
    for i in range(1, 61):
        term *= x/i
        total += term
    return total, total + term*x/61/(1-x/62)


def up(x, n):
    # Binary powers rounded upwards on a 40-place grid.
    s = 10**40
    v = -(-x.numerator*s//x.denominator)
    y = s
    while n:
        if n & 1:
            y = -(-v*y//s)
        v = -(-v*v//s)
        n //= 2
    return F(y, s)


assert exp_bounds(F(69375, 100000))[0] > 2
for m, p in [(10, F(335, 1000)), (32, F(115, 1000))]:
    assert 1/(1+exp_bounds(F(m, 16))[1]) > p > 1/(1+exp_bounds(F(m+1, 16))[0])
z = F(1, 32)
lo, hi = exp_bounds(F(7, 2))
assert hi - lo < F(1, 10**45)
assert z*z/(8*(1+z)*(1-z/3)) + F(1, 2**30) + F(1, 10**45) < F(2, 10000)
assert F(115, 1000)+F(115, 1000)**2/2 > F(12, 100)
assert 33*3 < 100
print("Occupation cells and roundings verified")

# k, eta in ten-thousandths, A and D in millionths.
data = {}
for k, price, spread, mark in [
    (1, 9400, 1947889, 1947879),
    (6, 9738, 1962473, 1616772),
    (7, 9738, 1978519, 1620430),
    (8, 9875, 1768515, 1513895),
    (9, 9970, 1685933, 1462754),
]:
    log = Path(__file__).with_name("h%d.log" % k).read_text().splitlines()
    assert log[-1] == f"PASS {price} horizon {k}"
    assert log[-2] == f"marked {mark}"
    a = log[-3].split()
    assert a[1:3] == ["gap", "0"] and a[-2:] == ["failing", "0"]
    assert int(a[6]) == spread and int(a[8]) <= spread <= 2000000
    data[k] = F(price, 10000), F(mark, 10**6)
    print("horizon", k, "eta", price, "spread", spread, "at mark", mark)

q = F(9925, 10000)
for k, m, b, n, residual in [
    (1, 89, F(194, 100), 11, 0),
    (6, 500, 42, 299, 12740),
    (7, 450, 28, 556, 6240),
    (7, 500, 41, 299, 12650),
    (7, 700, 128, 221, 23250),
    (8, 500, 41, 4098, 920),
    (8, 550, 60, 900, 4610),
    (9, 800, 386, 3132, 1900),
    (9, 1000, 1137, 2675, 2750),
]:
    eta, D = data[k]
    x = max(q**k/b, q**m)
    assert x < q and D > 1/q
    r = eta * (max(1, D*x) if k == 1 else 1+(D-1/q)*x)
    assert b*up(r, n) < 1
    if residual:
        y = eta + F(residual, 10**6)
        assert (1-q**(m-1))*y+eta*D*q**m < 1
    print(k+1, "through", m, "b", b, "factor up in billionths",
          -(-r.numerator*10**9//r.denominator), "above 1/", n,
          "sufficient extra millionths", residual if residual else "n/a")
