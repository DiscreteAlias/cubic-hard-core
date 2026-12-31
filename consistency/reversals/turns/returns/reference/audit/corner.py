"""An actual source agrees for two levels, then the walk revisits the deleted root."""
import sys
from itertools import product

if not __debug__:
    raise RuntimeError("enable assertions")

# This check only requires the rows with the indicated numbers and targets.
with open(sys.argv[1], encoding="ascii") as table:
    assert int(next(table)) == 359225
    data = [tuple(map(int, line.split())) for line in table]
    assert len(data) == 359225

orders = "04231", "02431", "20431", "03241", "03421"
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)


def exits(row):
    prev, degree, *dest = data[row]
    children = {data[j][0]: j for j in dest}
    assert len(children) == degree == len(dest)
    return children


def neg(u):
    return tuple(-x for x in u)


def add(u, v):
    return tuple(a+b for a, b in zip(u, v))


def step(frame, j):
    x, y, z = frame
    return (x, y, neg(y), z, neg(z))[j]


def turn(frame, prev, j):
    if j == 0:
        return frame
    z = frame[2 if j <= 2 else 1]
    if (32262998 >> (5*prev+j)) & 1:
        z = neg(z)
    return step(frame, j), frame[0], z


def physical(state):
    graph, x, frame, prev = state
    available = graph - {x}
    for j in map(int, orders[prev]):
        y = add(x, step(frame, j))
        if y in available:
            yield j, (available, y, turn(frame, prev, j), j)
            available = available - {y}


root = (-1, 0, 0)
box = set(product(range(-5, 6), repeat=3))
state = box - {root}, (0, 0, 0), (X, Y, Z), 0
row = 0
for j in map(int, "0001200344"):
    state = dict(physical(state))[j]
    row = exits(row)[j]
assert row == 61 and data[row][0] == 4
assert state[1:] == ((-1, 0, -1), (neg(X), neg(Y), Z), 4)
arms = dict(physical(state))
assert set(arms) == set(exits(row)) == {0, 1, 2, 4}
visible = {}
paths = 0
for j, arm in arms.items():
    shell = dict(physical(arm))
    assert set(shell) == set(exits(exits(row)[j]))
    assert sum(1 << k for k in shell) == {0: 31, 1: 27, 2: 11, 4: 31}[j]
    for k, child in shell.items():
        paths += 1
        visible.setdefault(child[1], []).append((j, k))
assert (paths, len(visible)) == (17, 12)
assert {k for routes in visible.values() if len(routes) == 2
        for j, k in routes if j == 2} == {1, 3}

corner = dict(physical(arms[0]))[3]
assert add(corner[1], step(corner[2], 2)) == root
assert 2 not in dict(physical(corner))
for j, target in zip((0, 3, 2), (99438, 99595, 99633)):
    row = exits(row)[j]
    assert row == target
print("row 61 physical 17 paths 12 sites, walk 032 hits deleted root")
