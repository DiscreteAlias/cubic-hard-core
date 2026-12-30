"""Upper bounds on V for an incoming 1 with d=5, by free outer count."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "feasibility"))
from ordinary import add, load, neg, norm, steps

if not __debug__:
    raise RuntimeError("assertions required")

c = load()[1, 5]
shell = [x for x in product(range(-2, 3), repeat=3) if norm(x) == 2 and x[0] >= 0]
assert len(shell) == 13
terms = []
for mask in range(32):
    blocked = sum(1 << j for j, x in enumerate(shell)
                  if any(mask >> i & 1 and norm(add(x, neg(u))) == 1
                         for i, u in enumerate(steps)))
    value = sum(a for m, a in c.items() if m & ~mask == 0)
    terms.append((blocked, value))

best = [F(-10**6)]*14
for free in range(1 << len(shell)):
    size = free.bit_count()
    den = 1 << size
    num = c[0]*den  # center occupied
    for blocked, value in terms:
        ways = 1 << (free & ~blocked).bit_count()
        den += ways
        num += ways*value
    best[size] = max(best[size], F(num, den))
assert best[5] > 0
for k, cutoff in enumerate((-139900, -77630, -29952, -11601), start=1):
    assert max(best[:k+1]) < cutoff
print("8192 masks, first positive at five free sites PASS")
