"""Physical return at the last vertex of an incoming four-site straight line."""
from ctypes import CDLL, POINTER, c_uint, c_uint64
from functools import cache
from struct import unpack_from
from sys import argv
from pathlib import Path

if not __debug__:
    raise ArithmeticError("enable assertions")

# Layer masks go from one end of the 4 by 5 by 11 box to the other.
lib = CDLL(str(Path(argv[1]).resolve()))
lib.count_box.argtypes = [POINTER(c_uint), POINTER(c_uint64)]
lib.count_box.restype = None
S = 2**80
layer = 2**20 - 1
partial = argv[-1] == "--partial13"
assert len(argv) == 5 + partial
height = [Path(a).read_bytes() for a in argv[3:5]]
assert [len(h) for h in height] == [359225*64, 359225*192]
with open(argv[2]) as f:
    assert int(next(f)) == 359225
    rows = [list(map(int, line.split())) for line in f]
assert len(rows) == 359225
order = ["04231", "02431", "20431", "03241", "03421"]
axis = 1, 4, 20
zmask = (1 << 220) - 1


@cache
def count(mask):
    assert 0 <= mask <= zmask
    planes = (c_uint*11)(*((mask >> (20*i)) & layer for i in range(11)))
    out = (c_uint64*2)()
    lib.count_box(planes, out)
    return out[0] + (out[1] << 64)


def prob(mask, v):
    assert mask >> v & 1
    den = count(mask)
    num = den - count(mask ^ (1 << v))
    assert 0 < 2*num <= den
    return num, den


def mark(mask, v):
    a, b = prob(mask, v)
    return 115*b <= 1000*a <= 335*b


def price(mask, v, r):
    a, b = prob(mask, v)
    t, x = 0, S
    for k in range(1, 81):
        x = (x*a)//b
        t += x//k
    # Error < 2 units per term of the log and < 1 for the tail.
    out = []
    for data in height:
        i = r if len(data) == 359225*64 else 3*r+2
        h = unpack_from("=16i", data, i*64)
        for u in (t, t+161):
            out.append(min((c << 56)+j*u for j, c in enumerate(h)))
    return out


def valid(v, d):
    for step, size in zip(axis, (4, 5, 11)):
        if abs(d) == step:
            return 0 <= v//step % size + d//step < size
    raise AssertionError


def children(mask, v, r, frame):
    i, length, *dest = rows[r]
    assert len(dest) == length
    x, y, z = frame
    mask ^= 1 << v
    for j in map(int, order[i]):
        d = (x, y, -y, z, -z)[j]
        u = v + d
        if not valid(v, d) or not(mask >> u & 1):
            continue
        nr, = [k for k in dest if rows[k][0] == j]
        last = z if j <= 2 else y
        if (32262998 >> (5*i+j)) & 1:
            last = -last
        yield mask, u, nr, (d, x, last) if j else frame
        mask ^= 1 << u


def visit(mask, v, r, frame, flag=True, step=1):
    kids = list(children(mask, v, r, frame))
    full = len(kids) == 5
    if step == target and not (flag and full):
        return None
    if step == target-1 and not full:
        return None
    end = flag and full and mark(mask, v)
    if end != (step == target):
        return None
    if end:
        marked.append(v)
        terms = [price(m, u, nr) for m, u, nr, _ in kids]
    else:
        terms = [t for k in kids if (t := visit(*k, full, step+1)) is not None]
    if not terms:
        return None
    a, b = prob(mask, v)
    return [(a*sum(w) + (b-1 if j % 2 else 0))//b for j, w in enumerate(zip(*terms))]


def ratio(lo, hi, base_lo, base_hi, scale=10**10):
    assert lo == 0 or scale*lo % base_hi != 0
    assert hi == 0 or scale*hi % base_lo != 0
    return scale*lo//base_hi, (scale*hi+base_lo-1)//base_lo


def setup():
    y, z = 1, 5
    # Plus x first at the root, then twice in the prescribed order.
    root = 4*y+20*z
    initial = zmask ^ (1 << root)
    grand = (initial, root+1, 0, axis)
    kids = list(children(*grand))
    assert len(kids) == 5
    parent = kids[0]
    kids = list(children(*parent))
    assert len(kids) == 5 and mark(*parent[:2])
    start = kids[0]
    m, v, r, frame = start
    assert (v, r, frame) == (root+3, 6, axis)
    print("sites", zmask.bit_count(), "count", count(zmask), "parent", *prob(*parent[:2]),
          "start", *prob(m, v), flush=True)
    h = price(m, v, r)
    return start, h


def later():
    # Select two subtrees after applying the prescribed sibling deletions.
    m, v, _, _ = start
    kids = list(children(*start))
    assert len(kids) == 4
    a, b = prob(m, v)
    total = 0
    for k, delta in ((3, 4), (0, -20)):
        marked.clear()
        assert kids[k][1] - v == delta
        out = visit(*kids[k], False, 2)
        # Retain only the lower pressure-height component. The initial
        # source is nonfull so each child starts with the fresh flag.
        add = (a*out[2]//b)*10**10//base[3]
        total += add
        print("step", delta, "marks", len(marked), "h lower", add, flush=True)
    assert total > 7544800
    # Read the earlier lower endpoints from the verified log.
    rows12 = Path(__file__).with_name("box.log").read_text().splitlines()
    h = {int(f[1]): int(f[-2]) for f in map(str.split, rows12) if f[0] == "length"}
    assert sorted(h) == list(range(1, 13))
    h[13] = total
    cuts = Path(__file__).resolve().parents[1]/"adjusted"/"audit"/"cuts.log"
    eta = {7: 973800, 8: 973800, 9: 987500, 10: 997000}
    tested = 0
    for row in cuts.read_text().splitlines():
        f = row.split()
        if f[-1] == "n/a":
            continue
        k, m, y = int(f[0]), int(f[2]), int(f[-1])
        lower = sum(h[j] for j in range(k, 14))//2
        extra = y - eta[k]
        print("range", k, m, "extra millionths", extra, "half-sum lower", lower)
        assert m >= 13 and lower > extra*10000
        tested += 1
    assert tested == 8


start, base = setup()
if partial:
    marked = []
    target = 13
    later()
    raise SystemExit
assert count(zmask) == 10416761898924932374209440663328717821
g, h = [0], [0]
upper = 0
for target in range(1, 13):
    marked = []
    out = visit(*start) or [0]*4
    a, b = ratio(*out[:2], *base[:2])
    c, d = ratio(*out[2:], *base[2:])
    g.append(a)
    h.append(c)
    upper += b
    print("length", target, "marks", len(marked), "sites", len(set(marked)), "ends", 5*len(marked),
          "g", a, b, "h", c, d, flush=True)
    if target == 7:
        assert upper < 750000000
    if target == 8:
        assert (a, b, len(marked)) == (160973291, 160973292, 417)
        assert upper < 910000000
assert upper < 1200000000
assert sum(g[8:10]) > 232500000
assert sum(h[8:10]) > 2*126500000
assert sum(h[8:]) > 2*232500000
for k, m, u in [(6,500,12740), (7,450,6240), (7,500,12650), (7,700,23250),
                (8,500,920), (8,550,4610), (9,800,1900), (9,1000,2750)]:
    # Units of 10^-10 for a lower bound common to all heights of spread <= 2.
    lower = sum(h[k+1:])//2
    print("cut", k+1, m, "target", u*10000, "lower", lower)
    assert lower > u*10000
