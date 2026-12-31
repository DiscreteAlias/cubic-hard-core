"""Independent check of every unblocked occupation cap, including rounding."""
from collections import Counter, defaultdict
from functools import cache
from sys import argv

if not __debug__:
    raise ArithmeticError("enable assertions")

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)


def neg(v):
    return tuple(-x for x in v)


def directions(x, y, z):
    return x, y, neg(y), z, neg(z)


@cache
def cap(last, exits):
    # Use explicit coordinates and sum over occupied shell sites.
    contact = defaultdict(int)
    for k, row in enumerate(exits):
        u = directions(X, Y, Z)[k]
        if k == 0:
            axes = directions(X, Y, Z)
        else:
            third = Y if k >= 3 else Z
            if (32262998 >> (5*last+k)) & 1:
                third = neg(third)
            axes = directions(u, X, third)
        for j in row:
            v = tuple(x+y for x, y in zip(u, axes[j]))
            assert sum(map(abs, v)) == 2
            contact[v] |= 1 << k

    # dp[x] counts shell subsets blocking exactly the arms in x.
    dp = {0: 1}
    for mask in contact.values():
        nxt = Counter(dp)
        for x, w in dp.items():
            nxt[x | mask] += w
        dp = nxt
    occupied = sum(dp.values())
    vacant = sum(v * 2**(5-x.bit_count()) for x, v in dp.items())
    return -(-1000*occupied // (occupied+vacant))


with open(argv[1]) as f:
    n = int(f.readline())
    rows = [tuple(map(int, line.split())) for line in f]
symbols = [r[0] for r in rows]
edges = [{symbols[x]: x for x in r[2:]} for r in rows]
assert n == len(rows) == 359225
assert all(r[1] == len(e) == len(r)-2 for r, e in zip(rows, edges))

with open(argv[2]) as f:
    saved = list(map(int, f))
assert len(saved) == n
for i, e in enumerate(edges):
    b = 0
    if len(e) == 5:
        b = cap(symbols[i], tuple(tuple(sorted(edges[e[j]])) for j in range(5)))
    assert b == saved[i], (i, b, saved[i])

assert saved[9] == 427
print("checked", n-saved.count(0), "full rows,", cap.cache_info().misses,
      "profiles and", len(set(saved))-1, "distinct positive caps")
