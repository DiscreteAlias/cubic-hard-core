"""Immediate physical return in the pair height.

Run python3 -IB witness.py walk.txt p1.bin with the canonical walk
and the pressure table exported for q=9925, alpha=8900, band=1100.
"""
from fractions import Fraction as F
from functools import cache
from struct import unpack
from sys import argv

if not __debug__:
    raise ArithmeticError("enable assertions")

# The root is the left tip of a straight tail. All incoming symbols on
# the central path are zero, so the direction order is always 04231.
arms = ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))
points = [(x, 0, 0) for x in range(-5, -2)]
points += [(x, y, z) for x in range(-2, 2) for y, z in arms]
adj = [sum(1 << j for j, b in enumerate(points)
           if sum(abs(x-y) for x, y in zip(a, b)) == 1) for a in points]


@cache
def count(mask):
    if mask == 0:
        return 1
    i = mask.bit_length() - 1
    rest = mask ^ (1 << i)
    return count(rest) + count(rest & ~adj[i])


def read_heights(path):
    with open(path, "rb") as f:
        result = {}
        for row in (8, 27, 15, 21, 9):
            # Three groups of 16 native int32 values, last group for
            # at least two preceding full occurrences.
            f.seek((3*row+2)*64)
            result[row] = unpack("=16i", f.read(64))
        return result


def bounds(row, p):
    # Bound the omitted terms in -log(1-p) by a geometric series.
    t = sum(p**j/j for j in range(1, 25))
    def h(x):
        return min(F(w, 1 << 24)+j*x for j, w in enumerate(weights[row]))
    return h(t), h(t + p**25/(25*(1-p)))


def occupation(i, mask):
    assert mask >> i & 1
    return F(count(mask & ~adj[i] & ~(1 << i)), count(mask))


def check(walk):
    with open(walk) as f:
        assert int(next(f)) == 359225
        prefix = [list(map(int, next(f).split())) for _ in range(28)]
    for r, nxt in zip((0, 5, 6, 7, 8), (5, 6, 7, 8, 8)):
        assert prefix[r][0] == 0 and nxt in prefix[r][2:]
    children = {prefix[v][0]: v for v in prefix[8][2:]}
    rows = [children[j] for j in (0, 4, 2, 3, 1)]
    assert rows == [8, 27, 15, 21, 9]

    mask = (1 << len(points))-1
    degrees = []
    for x in range(-5, 0):
        i = points.index((x, 0, 0))
        degrees.append((adj[i] & mask).bit_count())
        if x == -1:
            parent = occupation(i, mask)
        mask ^= 1 << i
    origin = points.index((0, 0, 0))
    degrees.append((adj[origin] & mask).bit_count())
    p = occupation(origin, mask)
    assert degrees == [1, 1, 1, 5, 5, 5]
    assert parent == F(1552, 7569) and p == F(1296, 6017)
    assert all(F(115, 1000) < u < F(335, 1000) for u in (parent, p))
    mask ^= 1 << origin
    exits, ps = [], []
    for j in (0, 4, 2, 3, 1):
        i = points.index((int(j == 0), *arms[j]))
        exits.append((adj[i] & mask).bit_count())
        ps.append(occupation(i, mask))
        mask ^= 1 << i
    assert exits == [4, 2, 2, 2, 2]
    assert ps == [F(625, 4721)] + [F(1, 4)]*4
    a, b = bounds(8, p)
    lo, hi = zip(*(bounds(r, u) for r, u in zip(rows, ps)))
    lower, upper = p*sum(lo)/b, p*sum(hi)/a
    assert F(1057175698, 10**9) < lower <= upper < F(1057175699, 10**9)
    print("degrees", degrees, "exit degrees", exits)
    print("pair occupations", parent, p, "children", *ps)
    print("R1 h / h in (1.057175698, 1.057175699)")


if __name__ == "__main__":
    weights = read_heights(argv[2])
    check(argv[1])
