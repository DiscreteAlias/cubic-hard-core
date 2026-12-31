"""Check coupled/grid.py with a different pair of series. No horizon sweep."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import re
import subprocess
import sys

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("Run python3 -IB tangent.py path/to/coupled")

folder = Path(sys.argv[1])
source = (folder / "certify.cpp").read_text()
rates = re.findall(r"constexpr int rates\[\]\s*=\s*\{([^}]+)\}", source)
assert len(rates) == 2
A, D = 10**30, 2**30


def lower(y):
    return F(int(y*A), A)


def upper(y):
    return F(int(y*A)+1, A)


def atanh_sum(y):
    return sum(2*y**(2*i+1)/(2*i+1) for i in range(16))


def exact_grid(M, B):
    values = subprocess.check_output(
        [sys.executable, "-IB", str(folder / "grid.py"), str(M)])
    entries = list(map(int, values.split()))
    assert len(entries) == 14*M
    for m in range(7*M//2):
        c = F(2*m+1, 2*M)
        # Alternating Taylor pair for exp(-c/8), raised to the eighth power.
        assert 0 < c/8 < 1
        v = sum((-c/8)**i/factorial(i) for i in range(20))
        assert v > 0
        x0 = lower(v**8)
        x1 = upper((v+(c/8)**20/factorial(20))**8)
        # log(1+x) = 2 atanh(x/(2+x)) with a geometric upper tail.
        y0 = lower(x0/(2+x0))
        y1 = upper(x1/(2+x1))
        assert 0 < y0 <= y1 < 1
        t0 = atanh_sum(y0)
        t1 = atanh_sum(y1)+2*y1**33/(33*(1-y1*y1))
        for j, z in enumerate([F(-1, 2*M), F(1, 2*M)]):
            u0, u1 = x0/(x0+1+z), x1/(x1+1+z)
            lo = t0-z*(u0 if z < 0 else u1)
            hi = t1-z*(u1 if z < 0 else u0)
            p, t = entries[4*m+2*j:4*m+2*j+2]
            assert p-1 < u0*D <= u1*D <= p
            assert t <= lo*B <= hi*B < t+1
            assert 0 < p <= D*51//100 and 0 < t < B
    print(f"M={M}, {7*M} directed endpoint pairs exact")


for M, K, B, limit, cap, group in [(16, 32, 2**24, 20, 9, 1), (32, 64, 2**22, 46, 18, 0)]:
    exact_grid(M, B)
    height = 5*limit*B
    step = (7*M-1)*(B//(2*M))
    numerator = (height+(K-1)*7*B//2)*(D*51//100)+D-1
    assert height+step < 2**31
    assert numerator < 2*10**18
    assert numerator//D < 2**31
    assert (K-1)*B < 2**31
    assert (K-1)*limit*B < 2**63
    assert cap*B*limit*B+limit*B < 2**63
    assert 10000*limit*B < 2**63
    print(f"Midpoint sum <= {height+step}, product with rounding <= {numerator}, "
          f"quotient <= {numerator//D}")
    factors = list(map(int, rates[group].split(",")))
    for r in factors:
        assert 0 < r < 10000
        for k in range(K):
            i, z = divmod(k*r, 10000)
            assert 0 <= i < i+1 < K
            assert (10000-z)*i+z*(i+1) == k*r
    print(f"Scaled slopes checked: {K*len(factors)}")
