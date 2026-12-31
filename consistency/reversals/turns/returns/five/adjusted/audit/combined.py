"""Gap and switch costs using the direct last step and the earlier knot comparisons."""
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
assert "direct D 1420590 slack " in (here/"result7.log").read_text()
assert [int(x) for x in (here.parent/"joins.log").read_text().split()[:10:2]] == [3078345, 1162171, 1949565, 1039627, 2044252]
Q, eta, D = map(F, ("0.9925", "0.9738", "1.420590"))
qB, qI, pB, pI = map(F, ("0.9980472", "0.9996", "0.723756", "0.41"))
gb, bg, ig, bi = map(F, ("3.078345", "1.162171", "1.949565", "1.039627"))
eps = F(1, 10**6)


def bound(c, q, n):
    assert 0 < q < 1 and c > 1
    assert c.numerator*q.numerator**n < c.denominator*q.denominator**n


def price(g, a, cap):
    g, a, cap = map(F, (g, a, cap))
    assert Q < qB < g < qI
    z = 1/g
    x = max(Q**7*z**8/a, Q**500*z**501)
    r = eta*max(z, D*x, *(z**j + x*(D-Q**(1-j)) for j in range(2, 8)))
    assert r+eps < 1 and z*eta*D+eps < cap
    print("gap rate", g, "divisor", a, "height cap", cap)
    return g, a, cap


def span(name, c, u, v, d, n):
    bound(c, u, n)
    bound(c, v/u, d+1)
    print(name, "span at most", d, "rate greater than 1/"+str(n))


g, a, cap = price("0.99863", "20.805", "1.385271")
bound(a, g, 2214)
print("G rate greater than 1/2214")
span("B-G", a*gb*bg*cap/pB, qI, g, 5107, 12396)
span("I-G-B", a*gb*bi*ig*cap/(pB*pI), qI, g, 6599, 16014)
g, a, cap = price("0.99905", "17.693", "1.384688")
span("G-B", a*gb*bg*cap/pB, g, qB, 4776, 5047)
