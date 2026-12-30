"""Standalone audit of the four-arm classifier; Python standard library only.

No repository imports. Build upper bounds from forward walks. Construct lower
bounds with infinite line tests and compute exact finite partition functions.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from typing import NamedTuple

if not __debug__:
    raise RuntimeError("The audit requires assertions.")

V = tuple[int, int, int]
O = (0, 0, 0)
X, Y, Z = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def neg(x):
    return tuple(-i for i in x)


def add(x, y):
    return tuple(i+j for i, j in zip(x, y))


def dot(x, y):
    return sum(i*j for i, j in zip(x, y))


def norm(x):
    return sum(map(abs, x))


def distance(x, y):
    return abs(x[0]-y[0]) + abs(x[1]-y[1]) + abs(x[2]-y[2])


def directions(axes):
    a, b, c = axes
    return a, neg(a), b, neg(b), c, neg(c)


def symbols(axes):
    d = directions(axes)
    return (d[0], *d[2:])


arms = symbols((X, Y, Z))
orders = ['05342', '03542', '30542', '04352', '04532']


def order(axes, prev):
    return tuple(directions(axes)[int(n)] for n in orders[prev])


def advance(axes, prev, move):
    if not move:
        return axes
    step = symbols(axes)[move]
    z = axes[2 if move in (1, 2) else 1]
    return (step, axes[0], neg(z) if 32262998 & (1 << (5*prev+move)) else z)


# A ray includes its starting point. For two rays the displacement in an
# individual coordinate takes all integers in the interval determined by
# the signs of the two directions. Each parameter affects just one axis.
def minsep(ray, s):
    base, d = ray
    loc, f = s
    total = 0
    for u, v, i, j in zip(base, loc, d, f):
        if u > v and i >= 0 and j <= 0:
            total += u-v
        if u < v and i <= 0 and j >= 0:
            total += v-u
    return total


class History(NamedTuple):
    word: tuple
    removed: frozenset
    approach: tuple | None  # starts one step behind first vertex


def history(word):
    axes = (X, Y, Z)
    position = O
    visited = []
    removed = set()
    for prev, move in zip(word, word[1:]):
        chosen = symbols(axes)[move]
        row = order(axes, prev)
        removed.add(position)
        removed.add(add(position, neg(axes[0])))
        for step in row[:row.index(chosen)]:
            removed.add(add(position, step))
        position = add(position, chosen)
        if position in removed:
            return None
        visited.append(position)
        axes = advance(axes, prev, move)

    # Project the entire finite construction into source coordinates.
    def local(p):
        return tuple(dot(add(p, neg(position)), a) for a in axes)

    tail = (local(neg(X)), tuple(dot(neg(X), a) for a in axes))
    # An infinite straight past with initial symbol 0 can meet no later vertex.
    valid = word[0] == 0 and all(minsep(tail, (local(p), O)) for p in visited)
    return History(word, frozenset(map(local, removed)), tail if valid else None)


class Candidate(NamedTuple):
    h: int
    shell: tuple
    i: V
    x: V
    k: V
    degree: tuple


def shapes():
    # Brute force over ambient points, without assuming the triangle structure.
    points = [p for p in product(range(-2, 3), repeat=3) if norm(p) == 2]
    for h in range(5):
        active = [a for a in arms if a != arms[h]]
        contact = {p: {a for a in active if distance(p, a) == 1} for p in points}
        for shell in combinations([p for p in points if contact[p]], 5):
            counts = Counter(a for p in shell for a in contact[p])
            if sum(counts.values()) < 9:
                continue
            for i in active:
                if i == X or counts[i] != 1:
                    continue
                x, = [p for p in shell if i in contact[p]]
                if len(contact[x]) != 2:
                    continue
                k, = contact[x]-{i}
                yield Candidate(h, shell, i, x, k, tuple(sorted(counts.values())))


def isolated_ray(base, d, core, old):
    ray = (add(base, d), d)
    assert dot(base, d) > 0
    if any(minsep(ray, (p, O)) <= 1 for p in core if p != base):
        return None
    if minsep(ray, old.approach) == 0:
        return None
    if any(minsep(ray, (p, O)) == 0 for p in old.removed):
        return None
    return ray


def choose(old, core, c, options):
    if not old.approach or any(not minsep(old.approach, (p, O)) for p in core):
        return
    for d in (c.i, c.k):
        ray = isolated_ray(c.x, d, core, old)
        if not ray:
            continue
        if not options:
            return old.word, d, None
        for r, m in options:
            other = isolated_ray(r, m, core, old)
            if other and minsep(ray, other) > 1:
                return old.word, d, (r, m)


def candidates(depth):
    types = list(shapes())
    for ell in range(1, 5):
        walks = [
            walk for start in product(range(5), repeat=depth)
            if (walk := history((*start, ell)))
        ]
        for c in types:
            row = tuple(a for a in order((X, Y, Z), ell) if a != arms[c.h])
            core = {O, *row, *c.shell}
            legal = [old for old in walks if old.removed.isdisjoint(core)]
            if not legal:
                continue
            j, t = row.index(c.i), row.index(c.k)
            middle = row[j+1:t]
            opts = [
                (p, m) for m in middle for p in c.shell if distance(p, m) == 1
                and all(distance(p, b) != 1 for b in row[t:])
            ]
            group = ('prior' if t < j else 'next' if t == j+1 else
                     'cut' if opts else 'retained')
            witness = next((out for h in legal if (out := choose(h, core, c, opts))), None)
            yield ell, c, row, group, witness


def ray_nodes(p, d, n):
    for _ in range(n):
        p = add(p, d)
        yield p


def walk_to_tip(ell, c, branch, line, nodes):
    pos, axes = O, (X, Y, Z)
    remaining = set(nodes)
    for target in [branch, c.x, *line]:
        step = add(target, neg(pos))
        assert target in remaining and norm(step) == 1
        sym = symbols(axes).index(step)
        row = order(axes, ell)
        remaining.remove(pos)
        for vec in row[:row.index(step)]:
            remaining.discard(add(pos, vec))
        pos = target
        axes, ell = advance(axes, ell, sym), sym


def finite(case, nx, nr):
    # Count actual independent sets with the far tip occupied or unoccupied.
    # No effective activities, odds recursion or differentiated messages here.
    ell, c, row, group, (_, d, option) = case
    line = list(ray_nodes(c.x, d, nx))
    extra = list(ray_nodes(*option, nr)) if option else []
    tip = (extra or line)[-1]
    nodes = [O, *row, *c.shell, *line, *extra]
    assert len(nodes) == len(set(nodes))
    for route in (c.i, c.k):
        walk_to_tip(ell, c, route, line, nodes)
    bits = {p: 1 << j for j, p in enumerate(nodes)}
    neighbor = {
        bits[u]: sum(bits[v] for v in nodes if distance(u, v) == 1)
        for u in nodes
    }

    @cache
    def partition(mask):
        if not mask:
            return 1
        bit = mask & -mask
        rest = mask-bit
        return partition(rest)+partition(rest & ~neighbor[bit])

    def occupation(mask):
        return 1-F(partition(mask & ~bits[tip]), partition(mask))

    masks = [sum(bits.values()) & ~((1 << (j+1))-1) for j in range(5)]
    mu = list(map(occupation, masks))
    delta = mu[-1]-mu[0]
    assert (-1)**norm(tip)*delta > 0
    mass = [(b-a)/delta for a, b in zip(mu, mu[1:])]
    assert min(mass) >= 0 and sum(mass) == 1
    i, k = row.index(c.i), row.index(c.k)
    p = 1-F(partition(masks[i+1]), partition(masks[i]))
    F_ix = p*(mu[i+1]-occupation(masks[i+1] & ~bits[c.x]))/delta
    assert mass[i] == F_ix > 0
    if option:
        assert mass[k] == 0
    else:
        assert mass[k] >= {'prior': F(17, 642), 'next': F(149, 2176),
                           'retained': F(1, 128)}[group]*mass[i]
    partition.cache_clear()
    return mass[i]


def symbolic(case):
    # Effective activities R,S at shell sites r,x respectively. Enumerate
    # every independent set of the 9-vertex graph without v and group
    # its weight into coefficients of 1,R,S,RS for each vacant prefix.
    ell, c, row, group, (_, d, (r, m)) = case
    nodes = [*row, *c.shell]
    z = [[0]*4 for _ in range(5)]
    for bits in product(range(2), repeat=len(nodes)):
        occupied = {v for v, b in zip(nodes, bits) if b}
        if any(distance(a, b) == 1 for a, b in combinations(occupied, 2)):
            continue
        slot = (r in occupied)+2*(c.x in occupied)
        for j in range(5):
            if occupied.intersection(row[:j]):
                break
            z[j][slot] += 1

    # d_R log(Z_l/Z_j) = cross(j,l)/(Z_l Z_j); cross is quadratic in S.
    def cross(j, l):
        a, b, c, d = z[j]
        u, v, w, t = z[l]
        return (a*v-b*u, a*t+c*v-b*w-d*u, c*t-d*w)

    i, k = row.index(c.i), row.index(c.k)
    assert cross(k, k+1) == (0, 0, 0)
    for poly in (cross(i, i+1), cross(0, 4)):
        assert min(poly) >= 0 and max(poly) > 0
    assert all(min(col) > 0 for col in z)
    return cross(i, i+1), cross(0, 4)


def check():
    count = Counter(c.h for c in shapes())
    print("Unconstrained shapes by missing symbol", sorted(count.items()))
    assert count == {1: 28, 2: 28, 3: 28, 4: 28}
    for depth in (1, 2, 3, 4):
        cases = list(candidates(depth))
        keys = {(ell, c.h, c.i, c.shell) for ell, c, *_ in cases}
        assert len(keys) == len(cases)
        print("Incoming steps", depth, "upper bound", len(keys),
              "witnesses", sum(bool(e[-1]) for e in cases))
        if depth == 2:
            baseline = keys
        if depth >= 2:
            assert keys == baseline and all(e[-1] for e in cases)

    print("Incoming symbol, earlier, next, retained, cut")
    groups = ("prior", "next", "retained", "cut")
    for ell in range(1, 5):
        by_order = Counter(e[3] for e in cases if e[0] == ell)
        print(ell, *(by_order[g] for g in groups))
    degrees = Counter(e[1].degree for e in cases)
    totals = Counter(e[3] for e in cases)
    print("Arm degrees", sorted(degrees.items()))
    print("Order classes", sorted(totals.items()))
    assert degrees == {(1, 2, 2, 4): 108, (1, 2, 3, 3): 258}
    assert [totals[g] for g in groups] == [262, 63, 7, 34]

    print("Count and coefficients of the chosen-arm and parent polynomials")
    pairs = Counter(symbolic(e) for e in cases if e[3] == "cut")
    for (first, parent), multiplicity in sorted(pairs.items()):
        print(multiplicity, first, parent)
    for nx, nr in [(1, 1), (2, 3), (13, 12), (24, 31)]:
        for e in cases:
            finite(e, nx, nr)
        print("Lengths", nx, nr, "passed", len(cases), "finite derivative tests")
    B = 27*(16+F(1, 16)+2-F(2, 5))
    coeff = F(32, 33)*(F(17, 26)*16+F(16, 65)*(16+B))
    print("Retained coefficient", coeff, "<= 128")
    assert coeff <= 128


if __name__ == "__main__":
    check()
