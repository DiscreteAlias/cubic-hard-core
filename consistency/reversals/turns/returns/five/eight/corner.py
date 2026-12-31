"""Physical first returns on a 119-site induced graph.

Use python3 -IB corner.py walk.txt p1.bin counts.so w7.bin.
Append --through10 for the two further lengths.
Build counts.so with g++ -std=c++17 -O3 -fPIC -shared counts.cpp -o counts.so.
"""
from collections import Counter
from ctypes import CDLL, POINTER, c_int, c_uint64
from fractions import Fraction
from functools import cache
from pathlib import Path
from struct import unpack_from
from sys import argv

if not __debug__:
    raise ArithmeticError("enable assertions")

# Rows correspond to z=-5,...,0. The six entries for y=0,...,5
# store x=0,...,5 as successive bits from the least significant.
layers = ((0, 14, 6, 2, 0, 0), (6, 31, 7, 2, 2, 0),
          (13, 31, 31, 15, 2, 2), (31, 62, 62, 15, 15, 6),
          (31, 59, 63, 31, 31, 6), (7, 31, 31, 12, 6, 0))
points = [(-2, -1, 0), (-1, -1, 0), (0, -1, 0),
          (-1, 1, 0), (-2, 0, 0), (-1, 0, 1), (-1, 0, -1),
          (-1, 0, 0), (-1, -2, 0), (-1, -1, 1), (-1, -1, -1), (-2, 1, 0)]


def key(a):
    x, y, z = a
    return -x+y+z, x, y, z


# Index order only affects the cost of the independent-set count.
block = [(x, y, z) for z, layer in enumerate(layers, -5)
         for y, bits in enumerate(layer) for x in range(6) if bits >> x & 1]
points += sorted(block, key=key)
idx = {a: i for i, a in enumerate(points)}
assert len(points) == len(idx) == 119
adj = [sum(1 << j for j, b in enumerate(points)
           if sum(abs(x-y) for x, y in zip(a, b)) == 1) for a in points]
order = ("04231", "02431", "20431", "03241", "03421")
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)


lib = CDLL(str(Path(argv[3]).resolve()))
lib.setup.argtypes = [c_int, POINTER(c_uint64)]
lib.setup.restype = None
lib.independent.argtypes = [c_uint64, c_uint64, POINTER(c_uint64)]
lib.independent.restype = None
words = [u for m in adj for u in (m % (1 << 64), m >> 64)]
lib.setup(len(points), (c_uint64 * len(words))(*words))


@cache
def count(m):
    assert 0 <= m < 1 << len(points)
    pair = (c_uint64 * 2)()
    lib.independent(m % (1 << 64), m >> 64, pair)
    return pair[0] + (pair[1] << 64)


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
    assert m >> i & 1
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
    row = 3*r+2 if old else r
    w = unpack_from("=16i", prices, row*64)
    def h(t):
        return min((v << 40) + j*t for j, v in enumerate(w))
    return h(t), h(upper)


def returns(state, after, length, prefix="", only=None):
    m, i, _, _ = state
    full = (adj[i] & m).bit_count() == 5
    if (length <= 2 and not full) or (length == 1 and not after):
        return 0, 0, 0
    if full and after and band(*occupation(m, i)) != (length == 1):
        return 0, 0, 0
    prefix += "F" if full else "N"
    if only is not None and not only.startswith(prefix):
        return 0, 0, 0
    if length == 1:
        marked[prefix] += 1
    low, high, paths = 0, 0, 0
    for child in children(*state):
        if length == 1:
            l, u = height(*child)
            n = 1
        else:
            l, u, n = returns(child, full, length-1, prefix, only)
        low += l
        high += u
        paths += n
    if not paths:
        return 0, 0, 0
    a, b = occupation(m, i)
    return a*low//b, (a*high+b-1)//b, paths


def verify():
    # Start at (-2,-1,0), visiting (-1,-1,0) first.
    assert adj[0] & (1 << 1) and rows[0][0] == 0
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
    parent = Fraction(*occupation(*p[:2]))
    start = Fraction(*occupation(*s[:2]))
    assert parent == Fraction(43559118810848266564, 329758242019531092319)
    assert start == Fraction(4103637069150463659, 14993416771862530300)
    print("parent and start", parent, start)
    # Any noninitial full source needs six neighbors at the start.
    # The source is nonfull. A pair can only start at distance >=6.
    mask = s[0]
    six = [i for i in range(len(points)) if mask >> i & 1 and (adj[i] & mask).bit_count() == 6]
    starts = [i for i in six if any(adj[i] >> j & 1 for j in six)]
    assert Counter(sum(map(abs, points[i])) for i in starts) == {6: 10, 7: 12}
    assert [points[i] for i in six if i not in starts] == [(1, 2, -1)]
    for length in range(1, 8):
        assert returns(s, True, length) == (0, 0, 0)
    assert not marked
    print("no completions in the first seven steps")
    lo, hi = height(*s)
    for length in range(8, limit+1):
        marked.clear()
        l, u, n = returns(s, True, length)
        assert n == sum(marked.values())*5
        print(length, "marks", dict(sorted(marked.items())), "terminal paths", n,
              "ratio in trillionths", l*10**12//hi, (u*10**12+lo-1)//lo, flush=True)
        expected = ((27756772474, 858596155, 5913884506) if old else
                    (32334623761, 956399603, 6858600184))[length-8]
        assert n == (2115, 310, 6035)[length-8]
        assert expected*hi < l*10**12 <= u*10**12 < (expected+1)*lo
        if length == 8:
            assert marked == {"NNNNNNFF": 334, "NNNNFNFF": 89}
            groups = (23704622316, 4052150157) if old else (27626373330, 4708250431)
            for word, target in zip(("NNNNNNFF", "NNNNFNFF"), groups):
                marked.clear()
                a, b, paths = returns(s, True, 8, only=word)
                assert paths == marked[word]*5
                assert target*hi < a*10**12 <= b*10**12 < (target+1)*lo
                print(word, "terminal paths", paths, "ratio in trillionths", target, target+1)


limit = 10 if argv[-1] == "--through10" else 8
with open(argv[1]) as f:
    assert int(next(f)) == 359225
    rows = [list(map(int, line.split())) for line in f]
assert len(rows) == 359225
for path in [argv[2], *(argv[4:-1] if limit == 10 else argv[4:])]:
    prices = Path(path).read_bytes()
    assert len(prices) in (64*len(rows), 192*len(rows))
    old = len(prices) == 192*len(rows)
    marked = Counter()
    print("pressure height" if old else "seven-step height", flush=True)
    verify()
