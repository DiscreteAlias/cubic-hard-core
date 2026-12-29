"""Scalar extension checks, conditional on the specified integer certificates."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
L, U = F(".972"), F(".97770048")
slope = F("3.74")
unit = F(1, 10**6)


def slack(x):
    return unit * (1 + (180 - (1 - x) * (21 + slope * (4 + 1/x))) / 8)


def domain(v):
    assert U * ((1 + U) / (1 + v))**5 > L
    assert v / (1 + U / (1 + v)**5) < U


v = F(".977711")
domain(v)
for p in (F(".029"), F(".5")):
    gap = slack(p) - slope * (p + F(".001")) * (v - U) / U
    assert gap > F(".0000006")
    print("Two-endpoint test", p, gap)


def prob(t, n):
    return sum((-1)**(k + 1) * t**k / factorial(k) for k in range(1, n + 1))


old = []
for j in range(30, 683):
    x = prob(F(j, 1000), 4)
    y = min(F(1, 2), prob(F(j + 1, 1000), 3))
    gap = slack(x) - slope * y * (v - U) / U
    assert gap > F(".0000006")
    old.append((gap, j))
print("Original cell test", min(old)[1], float(min(old)[0]))


def log_bound(q):
    # For 1 <= u <= 2, put z=(u-1)/(u+1). Sum the odd series for
    # 2 atanh z through degree 5 and majorize the rest geometrically.
    def bound(u):
        z = (u - 1) / (u + 1)
        return 2 * (z + z**3 / 3 + z**5 / 5 + z**7 / (7 * (1 - z*z)))
    if q <= 1:
        return F(0)
    k = 0
    while q > 2:
        q /= 2
        k += 1
    return k * bound(F(2)) + bound(q)


v = F(".97772")
domain(v)
alpha, beta = 46 * unit, F("2.6") * unit
new = []
for j in range(30, 683):
    t = F(j, 1000)
    x = prob(t, 6)
    y = min(F(1, 2), prob(t + F(".001"), 7))
    assert 0 < x <= y <= F(1, 2)
    s = log_bound(v / sum(t**k / factorial(k) for k in range(1, 7)))
    gap = slack(x) - slope * y * (v - U) / U + alpha * (t - y * s) + beta * (1 - 5*y)
    new.append((gap, j))
print("Affine correction", min(new)[1], float(min(new)[0]))
assert min(new)[0] > F(".0000001")


# Reuse only the upper value at the selected endpoint of each chord.
for L, U, v in [
    (F(".972"), F(".97770048"), F(".977722")),
    (F(".97770048"), F(".9782"), F(".9782215")),
    (F(".97770048"), F(".9784"), F(".9784215")),
]:
    print("Top band and target", L, U, v)
    domain(v)
    alpha, beta = F("51.1") * unit, F("3.15") * unit
    tight = []
    for j in range(30, 683):
        t = F(j, 1000)
        a = prob(t, 6)
        b = min(F(1, 2), prob(t + F(".001"), 7))
        assert 0 < a <= b <= F(1, 2)
        Q = log_bound(v / sum(t**k / factorial(k) for k in range(1, 7)))
        pad = max(slack(a), unit * (188 - (1-a)*(4+slope*F("1.001"))/a) / 8)
        gap = pad - slope*b*(v-U)/U + alpha*(t-b*Q) + beta*(1-5*b)
        tight.append((gap, j))
    print("Selected endpoint correction", min(tight)[1], float(min(tight)[0]))
    assert min(tight)[0] > F(".00000006")
