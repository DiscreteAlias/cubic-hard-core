"""Independent mesh enclosures and the 1/5258 interpolation argument."""
from fractions import Fraction as F
from pathlib import Path
from sys import argv

if not __debug__:
    raise ArithmeticError("enable assertions")

B = 10**8
Q = F(9993, 10000)
d = F(1, 200)
M = F(13, 4)
H = F(13, 20)
cut = F(47, 200)
factor = B*d*d/(8*(1-d))*((1 + 1/(1+d/2))/2)**2
A = (1+d/4)*H
D = (1+d/4)*d*M + Q*F(9, 8)
# For 0 <= p <= cut both factors p(1-p) and H + M*d*p + M are increasing.
# For cut <= p <= 1/2 the second expression decreases from the cut.
assert 0 < cut < F(1, 2) and D > 0 and D-A-2*D*cut < 0
assert factor*cut*(1-cut)*(H+M*d*cut+M) < F(881, 4)
assert factor*(1-cut)*(A+D*cut) < F(881, 4)
assert F(881, 4)+133*H < 307
q = Q-F(133, B)
assert q == F(99929867, B)
assert F(997, 1000)*F(1251, 1250)**2 < q*q
assert q**5258 < F(1, 40) < q**5257
assert q > F(999, 1000)
print("One-step interpolation loss <220.25 units, Q'=99929867/100000000, frequency >1/5258")


def enclose(j):
    # e^s by a positive series. The ratios after term 42 are <= 3.47/43 < 1/10.
    s = F(j, 200)
    term = lower = F(1)
    for k in range(1, 43):
        term *= s/k
        lower += term
    upper = lower+term/9
    # (1+e^s)^-1 and 2 atanh(1/(1+2e^s)).
    pu = 1/(1+lower)
    scale = 10**20
    y0 = F(scale//(1+2*upper), scale)
    y1 = F(-(-scale//(1+2*lower)), scale)
    assert 0 < y0 <= y1 < F(17, 50)

    def poly(y):
        return 2*sum(y**m/m for m in range(1, 32, 2))

    return pu, poly(y0), poly(y1)+2*y1**33/(33*(1-y1*y1))


if len(argv) == 2:
    mesh = Path(argv[1]).read_text().splitlines()
    assert len(mesh) == 695
    for j, line in enumerate(mesh):
        p, t = map(int, line.split())
        hi, lo_t, hi_t = enclose(j)
        assert p >= B*hi and t <= B*lo_t <= B*hi_t <= t+1
        if j == 0:
            assert hi_t <= F(693148, 10**6)
    assert sum(F(1, m*33**m) for m in range(1, 4)) > F(30768, 10**6)
    print("Positive exponential series and atanh enclose all 695 mesh nodes")
elif len(argv) != 1:
    raise SystemExit("usage: python3 -IB scalar.py [mesh.txt]")
