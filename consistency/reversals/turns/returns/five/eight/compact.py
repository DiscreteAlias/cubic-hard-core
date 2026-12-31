"""Physical first returns on a 70-site induced graph.

Use python3 -IB compact.py walk.txt w7.bin with the canonical walk
and the accepted after-state intercepts at horizon seven.
"""
from fractions import Fraction
from functools import cache
from struct import unpack_from
from sys import argv

if not __debug__:
    raise ArithmeticError("enable assertions")

# Rows correspond to z=-3,...,0. The five entries for y=0,...,4
# store x=0,...,4 as successive bits from the least significant.
layers = ((0, 8, 12, 6, 0), (15, 31, 31, 30, 6),
          (15, 15, 31, 31, 12), (7, 15, 15, 12, 0))
points = [(-2, -1, 0), (-1, -1, 0), (0, -1, 0),
          (-1, 1, 0), (-2, 0, 0), (-1, 0, 1), (-1, 0, -1),
          (-1, 0, 0), (-1, -2, 0), (-1, -1, 1), (-1, -1, -1), (-2, 1, 0)]
points += sorted((x, y, z) for z, layer in enumerate(layers, -3)
                 for y, bits in enumerate(layer) for x in range(5) if bits >> x & 1)
idx = {a: i for i, a in enumerate(points)}
assert len(points) == len(idx) == 70
adj = [sum(1 << j for j, b in enumerate(points)
           if sum(abs(x-y) for x, y in zip(a, b)) == 1) for a in points]
order = ("04231", "02431", "20431", "03241", "03421")
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)


@cache
def count(m):
    if not m:
        return 1
    u = m & -m
    rest = m ^ u
    return count(rest) + count(rest & ~adj[u.bit_length()-1])


def occupation(m, i):
    assert m >> i & 1
    a, b = count(m & ~((1 << i) | adj[i])), count(m)
    assert 0 < 2*a <= b
    return a, b


def band(a, b):
    return 115*b <= 1000*a <= 335*b


def neg(a):
    return tuple(-s for s in a)


def children(m, i, r, frame):
    x, y, z = frame
    k = rows[r][0]
    m ^= 1 << i
    for j in map(int, order[k]):
        step = (x, y, neg(y), z, neg(z))[j]
        q = tuple(a+b for a, b in zip(points[i], step))
        if q not in idx or not (m >> idx[q] & 1):
            continue
        s, = [s for s in rows[r][2:] if rows[s][0] == j]
        last = z if j <= 2 else y
        if (32262998 >> (5*k+j)) & 1:
            last = neg(last)
        yield m, idx[q], s, (step, x, last) if j else frame
        m ^= 1 << idx[q]


# Integer lower and upper bounds in units of 2^-64.
B = 1 << 64


def height(m, i, r, frame):
    a, b = occupation(m, i)
    # Every term below is rounded down. Add one unit per term
    # plus a geometric bound for the omitted tail, using p<=1/2.
    t = sum(B*a**k // (k*b**k) for k in range(1, 57))
    upper = t + 56 + (B + 57*2**56-1)//(57*2**56)
    w = unpack_from("=16i", prices, r*64)
    def h(t):
        return min((v << 40) + j*t for j, v in enumerate(w))
    return h(t), h(upper)


def returns(state, after, length):
    m, i, _, _ = state
    full = (adj[i] & m).bit_count() == 5
    if length <= 2 and not full or length == 1 and not after:
        return 0, 0, 0
    if full and after and band(*occupation(m, i)) != (length == 1):
        return 0, 0, 0
    low, high, paths = 0, 0, 0
    for child in children(*state):
        if length == 1:
            l, u = height(*child)
            n = 1
        else:
            l, u, n = returns(child, full, length-1)
        low += l
        high += u
        paths += n
    if not paths:
        return 0, 0, 0
    a, b = occupation(m, i)
    return a*low//b, (a*high+b-1)//b, paths


def verify():
    # Start at (-2,-1,0), visiting (-1,-1,0) first.
    m = (1 << len(points))-2
    g = (m, 1, 0, (X, Z, neg(Y)))
    a = list(children(*g))
    assert len(a) == 5 and a[0][1] == 2 and a[1][1:3] == (7, 100292)
    p = a[1]
    b = list(children(*p))
    assert len(b) == 5 and b[-1][1:] == (idx[0, 0, 0], 102554, (X, Y, Z))
    assert band(*occupation(*p[:2]))
    s = b[-1]
    assert len(list(children(*s))) == 3
    print("parent and start", Fraction(*occupation(*p[:2])), Fraction(*occupation(*s[:2])))
    lo, hi = height(*s)
    short = [returns(s, True, k) for k in range(1,8)]
    low, high = sum(x[0] for x in short), sum(x[1] for x in short)
    print("through seven in trillionths", low*10**12//hi, (high*10**12+lo-1)//lo)
    assert 1000*high < 38*lo
    l, u, n = returns(s, True, 8)
    print("terminal paths", n, "ratio in trillionths", l*10**12//hi, (u*10**12+lo-1)//lo)
    assert n == 845 and 12662154966*hi < 10**12*l <= 10**12*u < 12662154967*lo


with open(argv[1]) as f:
    assert int(next(f)) == 359225
    rows = [list(map(int, line.split())) for line in f]
with open(argv[2], "rb") as f:
    prices = f.read()
assert len(rows) == 359225 and len(prices) == 64*len(rows)
verify()
