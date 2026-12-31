"""Recompute the limiting cell with arbitrary-precision integer arithmetic."""
from functools import cache
from mmap import ACCESS_READ, mmap
from struct import unpack_from
import sys

walk, grid, catalog, binary, report = sys.argv[1:]
B = 10**8
with open(report) as f:
    record = next(line for line in f if line.startswith("least slack "))
_, _, ratio, _, row, _, start, _, left = record.split()
row, start, left = map(int, (row, start, left))
expected, scale = map(int, ratio.split("/"))
with open(grid) as f:
    nodes = [tuple(map(int, line.split())) for line in f]
with open(walk) as f:
    n = int(next(f))
    rows = [list(map(int, line.split())) for line in f]
if len(rows) != n:
    raise ValueError("walk length")
with open(binary, "rb") as f:
    table = mmap(f.fileno(), 0, access=ACCESS_READ)


@cache
def children(v):
    return {rows[w][0]: w for w in rows[v][2:]}


@cache
def height(v, f):
    return unpack_from("<71i", table, (v*5+f)*71*4)


@cache
def arm(v, mask):
    terminals = [height(children(v)[k], 0) for k in range(5) if mask >> k & 1]
    if not terminals:
        return tuple(a*(nodes[0][1]+(a > 0)) for a in range(-37, 13))
    lines = [(16*sum(ds), k) for k, ds in enumerate(zip(*terminals), -18)]
    endpoints = {}
    d = len(terminals)
    for j in range(6*d, min(139*d, 694)):
        mid = (2*j+1)*B//400
        _, slope, base = min((b+k*mid, k, b) for b, k in lines)
        for u in (j, j+1):
            x = u*B//200
            endpoints[u] = max(endpoints.get(u, 0), base+slope*x)
    values = [(nodes[j][1], -(-nodes[j][0]*w//B)+16*750)
              for j, w in endpoints.items()]
    return tuple(max(z+a*(t+(a > 0)) for t, z in values) for a in range(-37, 13))


def sources():
    with open(catalog) as f:
        for line in f:
            inc, hole, _, first, *exits = map(int, line.split())
            if inc != rows[row][0]:
                continue
            if max(j for j in (161, 175, 189, 205, 222) if j <= first) != start:
                continue
            arms = [(j, exits[j]) for j in range(5) if j != hole]
            if not all(j in children(row) and
                       all(k in children(children(row)[j]) for k in range(5) if m >> k & 1)
                       for j, m in arms):
                continue
            profiles = [arm(children(row)[j], m) for j, m in arms]
            yield tuple(map(sum, zip(*profiles)))


upper = list(map(max, zip(*sources())))


def margin(reserve):
    room = []
    for j in (left, left+1):
        p, t = nodes[j]
        lower = min(16*d+k*(t+(k < 0)) for f in range(5)
                    for k, d in enumerate(height(row, f), -18))
        target = 99985000*lower - 16*B*reserve
        room.append([target-p*max(0, c-a*j*(B//200))
                     for a, c in enumerate(upper, -37)])
    return max((min(l, r), a) for a, (l, r) in enumerate(zip(*room), -37))


slack, slope = margin(700)
limit = 700 + slack//(16*B)
if scale != 16*B*B or slack != expected or margin(limit)[0] < 0 or margin(limit+1)[0] >= 0:
    raise ArithmeticError("cell mismatch")
print("integer check at slope", str(slope)+"/16", "margin", slack)
for reserve in (limit, limit+1):
    print("parent reserve", reserve, "margin", margin(reserve)[0])
