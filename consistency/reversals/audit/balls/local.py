"""Exact local tests for the two-ball exclusion, using occupied outer sets."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("run with assertions enabled")

data = Path(sys.argv[1]).read_bytes()
assert sha256(data).hexdigest() == "5d2786ffa3537794a7d750d8714932907a5b6fbdc245b7d8270aa8904051baa0"
masks, *rows = [list(map(int, line.split())) for line in data.splitlines()]
coeff = {(l, d): dict(zip(masks, values, strict=True)) for l, d, *values in rows}
assert sorted(coeff) == list(product(range(5), range(3, 6)))


def values(l, d):
    return [sum(c for m, c in coeff.get((l, d), {}).items() if m & s == m)
            for s in range(32)]


# The first entry represents the occupied center, distinct from the empty set.
high, low = [], []
for incoming, exits in product(range(5), range(1, 32)):
    degree = exits.bit_count()
    val = values(incoming, degree)
    key = {1: 1, 3: 8}.get(incoming, 0)
    if degree == 3 and exits & key:
        assert val == [17868 * (incoming == 3) - 1477427 * bool(s & key)
                       for s in range(32)]
        continue
    if degree == 5 and incoming in (1, 2):
        continue
    group = high if degree <= 3 or (degree == 4 and incoming == 0) else low
    for free in range(32):
        if free | exits == exits:
            configs = [val[0]] + [val[s] for s in range(32) if s | free == free]
            group.append(F(sum(configs), len(configs)))
assert len(high) == 634 and min(high) >= 0
assert len(low) == 416 and max(low) == -145613
assert 17868 - F(1477427, 65) < -4000
print(f"Star extrema  H >= {min(high)}  L+ <= {max(low)}")


def dist(x, y=(0, 0, 0)):
    return sum(abs(a-b) for a, b in zip(x, y))


directions = [(1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
outer = [x for x in product(range(-2, 3), repeat=3) if dist(x) == 2 and x[0] >= 0]
assert len(outer) == 13
adj = [sum(1 << j for j, e in enumerate(directions) if dist(e, x) == 1)
       for x in outer]
val = values(1, 5)
table = []
for occupied in range(1 << 13):
    blocked = 0
    for k, neighbors in enumerate(adj):
        if occupied >> k & 1:
            blocked |= neighbors
    # Count exact outer occupation patterns, starting with center occupied.
    z, total, vac, chosen = 1, val[0], 0, 0
    for s in range(32):
        if not s & blocked:
            z += 1
            total += val[s]
            if not s & 5:
                vac += 1
                chosen += bool(s & 16)
    table.append([z, total, vac, chosen])

# Sum over all occupied subsets of each free set.
for bit in range(13):
    for free in range(1 << 13):
        if free >> bit & 1:
            table[free] = [a+b for a, b in zip(table[free], table[free ^ (1 << bit)])]

slack = []
for z, total, vac, chosen in table:
    assert 8 * vac >= z > 0
    slack.append(F(5000000 * chosen - 2300000 * vac - 9 * (total + 4000 * z), z))
assert min(slack) == F(1850463, 74) > 0
print(f"Two-ball inequalities  {len(slack)}  minimum slack {min(slack)}")

for d, numerator in enumerate([1715730, 2117852, 2299808, 2403682, 2470880], 1):
    c = F(numerator, 10**7)
    assert ((d - c) / (d + 1)) ** (d + 1) <= c
a, c = F(46, 100), F(2332, 10000)
assert 1 + c < 6 * a and (1 - a) * ((4 + a - c) / 5) ** 5 < c
assert 999340**14000 * 10000 < 1000000**14000
print("Five degree bounds, improved bound and power comparison passed")

# Extension using a square at a degree-three center.
inverse_odds = 32 * F(16, 17) * F(32, 33) + 16 * F(16, 17) + 16
p_min = 1 / (1 + inverse_odds)
assert p_min == F(561, 34369) < F(1, 33)
assert 17868 - 1477427 * p_min < -6247
assert min(slack) > 9 * (6247 - 4000)
assert 9993349**13844 * 10000 < 10000000**13844
assert F(6247, 13844) > F(45, 100)
print("Extended threshold and frequency passed")
