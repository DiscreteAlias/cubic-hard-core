"""Independent integer check of ordinary drift. Includes the minimal quartet test."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import lcm, prod
from pathlib import Path
import sys

O = (0, 0, 0)
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
DIR = (X, Y, (0, -1, 0), Z, (0, 0, -1))
BACK = (-1, 0, 0)
BALL = frozenset(x for x in product(range(-2, 3), repeat=3) if sum(map(abs, x)) <= 2)
ORDER = ((0, 4, 2, 3, 1), (0, 2, 4, 3, 1), (2, 0, 4, 3, 1),
         (0, 3, 2, 4, 1), (0, 3, 4, 2, 1))


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def adjacent(x, y):
    return sum(abs(a - b) for a, b in zip(x, y)) == 1


@cache
def parent(l, i, x):
    """Where does child offset x lie in parent coordinates?"""
    u, v, w = X, Y, Z
    if i:
        u, v, w = DIR[i], X, Z if i <= 2 else Y
        if (32262998 >> (5*l + i)) & 1:
            w = tuple(-a for a in w)
    return tuple((x[0]+1)*a + x[1]*b + x[2]*c for a, b, c in zip(u, v, w))


def advance(l, i, sites):
    absent = (BALL - sites) | {O} | {DIR[a] for a in ORDER[l][:ORDER[l].index(i)]}
    return frozenset(x for x in BALL if parent(l, i, x) not in absent)


def geometries(hole):
    full = [(0, BALL - {BACK})]
    states = [(0, full[0][1])]
    for index, sites in states:
        l, saturated = full[index]
        for i in ORDER[l]:
            if DIR[i] not in sites:
                continue
            target = (i, advance(l, i, saturated))
            if target not in full:
                full.append(target)
            j = full.index(target)
            new = advance(l, i, sites)
            if j == hole:
                new -= {(0, 1, 1)}
            check(all((x in new) == (parent(l, i, x) in sites) for x in DIR),
                  'child star mismatch')
            if (j, new) not in states:
                states.append((j, new))
    return [(full[j][0], sites) for j, sites in states]


@cache
def outer(sites):
    return tuple(sorted(x for x in sites if sum(map(abs, x)) == 2 and
                        any(adjacent(x, v) for v in sites.intersection(DIR))))


def subsets(sites):
    for k in range(len(sites)+1):
        for t in combinations(sites, k):
            yield frozenset(t)


def select(frame, mask):
    return frozenset(x for j, x in enumerate(frame) if mask & (1 << j))


def check_budget():
    # The fully present forward star dominates all patterns of additional holes.
    bad = []
    for l in range(5):
        pins = {O}
        for i in ORDER[l]:
            frame = [parent(l, i, x) for x in DIR]
            for mask in range(32):
                if mask.bit_count() > 2:
                    continue
                for six in combinations(pins | select(frame, mask), 6):
                    if all(not adjacent(a, b) for a, b in combinations(six, 2)):
                        bad.append((l, i, mask))
            pins.add(DIR[i])
    check(bad == [(l, 1, 5) for l in range(5)], ('independent six-sets', bad))


@cache
def inside(sites):
    forw = sites.intersection(DIR)
    return [(a, frozenset(x for x in outer(sites) if any(adjacent(x, y) for y in a)))
            for a in [frozenset({O}), *subsets(forw)]]


@cache
def conflict(K):
    return next(((u, v) for u, v in combinations(sorted(K), 2) if adjacent(u, v)), None)


def measurements(l, sites, mix, fields, masks):
    """Integrate free outer spins exactly for each inner independent set and bit."""
    data = []
    for j, weight in enumerate((256-mix, mix)):
        n = {x: pair[j] for x, pair in fields.items()}
        for a, blocked in inside(sites):
            mass = weight * (512 ** (len(n)-len(blocked)))
            mass *= prod(512-n[x] for x in blocked)
            data.append((a, blocked, n, mass))

    @cache
    def vacancy(K):
        edge = conflict(K)
        if edge:
            u, v = edge
            return vacancy(K-{u}) + vacancy(K-{v}) - vacancy(K-{u, v})
        check(len(K) <= 5, ('over budget', K))
        ext = fields.keys() & K
        total = 0
        for a, blocked, n, mass in data:
            if a.isdisjoint(K):
                free = ext - blocked
                total += (mass // 512**len(free)) * prod(512-n[x] for x in free)
        return total

    def star(symbol, frame, K):
        available = set(frame) & sites
        base = [(a, b, n, w) for a, b, n, w in data if a.isdisjoint(K)]
        normal = sum(w for a, b, n, w in base)
        check(0 < normal == vacancy(K), ('normalization', K))
        moments = {}
        for mask in masks:
            S = select(frame, mask)
            if not S <= available:
                moments[mask] = Q(0)
                continue
            ext = S & fields.keys()
            direct = sum((w // 512**len(ext)) * prod(n[x] for x in ext)
                         for a, b, n, w in base if S-ext <= a and S.isdisjoint(b))
            via_five = sum((-1)**len(t) * vacancy(K | t) for t in subsets(S))
            check(direct == via_five, ('mass mismatch', K, S))
            check(0 <= direct <= normal // 2**len(S), ('event bound', K, S))
            moments[mask] = Q(direct, normal)
        return (symbol, len(available)), moments

    source = star(l, DIR, frozenset())
    pins = frozenset({O})
    for i in ORDER[l]:
        if DIR[i] in sites:
            frame = tuple(parent(l, i, x) for x in DIR)
            yield source, star(i, frame, pins)
            pins |= {DIR[i]}
    vacancy.cache_clear()


def rows(path):
    return [list(map(int, line.split())) for line in path.read_text().splitlines()]


def load_prices(path):
    masks, *raw = rows(path/'drift.txt')
    check(sorted(masks) == [x for x in range(32) if x.bit_count() <= 2 and x != 5],
          'wrong mask set')
    prices = {(l, d): dict(zip(masks, c, strict=True)) for l, d, *c in raw}
    check(len(prices) == len(raw), 'duplicate label')
    return masks, prices


def value(prices, star):
    label, moment = star
    return sum(c * moment[m] for m, c in prices.get(label, {}).items())


def edges(path, masks):
    for name, hole, count, exits in (('atoms', None, 167, 769), ('refit', 17, 209, 941),
                                    ('third', 9, 209, 937), ('fourth', 9, 210, 949)):
        geom = geometries(hole)
        check(len(geom) == (33 if hole else 23), 'geometry count')
        tables = rows(path/(name+'.txt'))
        check(len(tables) == count, 'column count')
        ne = 0
        for line, (index, mix, *raw) in enumerate(tables, 1):
            check(0 < index < len(geom) and 0 <= mix <= 256, (name, line))
            l, sites = geom[index]
            ext = outer(sites)
            check(len(raw) == 3*len(ext), ('bad exterior', name, line))
            fields = dict(zip(ext, zip(raw[::3], raw[1::3])))
            check(all(0 <= a <= b <= 256 for a, b in fields.values()), 'field bounds')
            if name == 'third' and line == 106:
                check(raw[3*ext.index((0, 1, -1))+2] == 132, 'ray source')
            for src, dst in measurements(l, sites, mix, fields, masks):
                ne += 1
                yield (name, line, dst[0][0]), src, dst
        check(ne == exits, 'exit count')
        print(name, count, ne)


def two_ball(prices, masks):
    @cache
    def count(G):
        if not G:
            return 1
        x = max(G, key=lambda u: sum(adjacent(u, y) for y in G))
        rest = G-{x}
        return count(rest) + count(frozenset(y for y in rest if not adjacent(x, y)))

    def physical(l, G, frame):
        def mass(S):
            if not S <= G:
                return 0
            residual = frozenset(y for y in G-S if not any(adjacent(x, y) for x in S))
            return Q(count(residual), count(G))
        moments = {m: mass(select(frame, m)) for m in masks}
        return ((l, len(G.intersection(frame))), moments), mass({O})

    # Start at -X. Include even the isolated -2X in the independent-set count.
    G = BALL - {BACK}
    source, p = physical(0, G, DIR)
    frame = tuple(parent(0, 2, x) for x in DIR)
    check(ORDER[0][:ORDER[0].index(2)] == (0, 4), 'physical order')
    target, _ = physical(2, G - {O, X, DIR[4]}, frame)
    drift = value(prices, source) - value(prices, target)
    check((p, drift) == (Q(131072, 285171), Q(-228310119837131, 855608057)), 'physical')
    print('physical p', p, 'drift', drift)


def bounds(prices, delta, source_max, target_min):
    # Condition on all sites outside the closed star. F indexes unblocked neighbors.
    vs = [Q(0)]
    lip = 0
    for (_, d), c in prices.items():
        lip = max(lip, sum(abs(v) for m, v in c.items() if m))
        for F in range(32):
            k = F.bit_count()
            if k <= d:
                numerator = sum(v * 2**(k-m.bit_count()) for m, v in c.items()
                                if m and (F & m) == m)
                vs.append(c[0] + Q(numerator, 1+2**k))
    osc = max(vs) - min(vs)
    check((min(vs), max(vs), lip) == (Q(-5909708, 9), Q(4549074, 17), 1477428), 'range')
    check(osc < 2*lip - delta, 'unmatched labels')
    check(delta/(2*lip) > Q('0.0003380333'), 'stationary distance')
    steps = osc // (delta-2*lip*Q('0.00016')) + 1
    check(steps == 1757, 'segment')
    error = 2*lip*Q('0.00016')
    n = (source_max - target_min + error) // (delta-error) + 1
    check(n == 948, 'segment with matched endpoints')
    print('range', min(vs), max(vs), 'L', lip, 'steps', steps, 'matched', n)


def solve(edges, masks):
    rows = {(label, m) for _, s, t in edges for label, p in (s, t) for m in masks if p[m]}
    rows.remove(min((label, m) for label, m in rows if m == 0))  # sum of label flows is zero
    n, scale = len(edges), 10**30
    check(len(rows) == n-1, 'support size')
    rows = sorted(rows)
    cols = []
    for _, (a, p), (b, q) in edges:
        col = [(a == l)*p[m] - (b == l)*q[m] for l, m in rows] + [Q(1)]
        d = lcm(*(v.denominator for v in col))
        cols.append((d, [int(v*d) for v in col]))

    # Approximate inverse of the square matrix A via fixed-point elimination.
    M = [[scale*u[i]//d for d, u in cols] + [scale*(i == j) for j in range(n)]
         for i in range(n)]
    for i in range(n):
        j = max(range(i, n), key=lambda j: abs(M[j][i]))
        M[i], M[j] = M[j], M[i]
        M[i] = [scale*v//M[i][i] for v in M[i]]
        for j in range(n):
            if j != i and M[j][i]:
                M[j] = [a - M[j][i]*b//scale for a, b in zip(M[j], M[i])]

    # Check ||I-RA||_infinity < 1/t exactly, where R is the right half / scale.
    t = 10**12
    for i, row in enumerate(M):
        r = [(k, v) for k, v in enumerate(row[n:]) if v]
        for j, (d, u) in enumerate(cols):
            err = sum(a*u[k] for k, a in r) - (i == j)*d*scale
            check(n*t*abs(err) < d*scale, 'inverse error')
    y = [row[-1] for row in M]
    check(min(y) > 0 and (t-1)*min(y) > max(y), 'weight error')
    return Q(min(y), scale) - Q(max(y), (t-1)*scale)


def check_pairs(data, masks):
    base = [m for m in masks if m.bit_count() < 2]
    pairs = [m for m in masks if m.bit_count() == 2]
    here = Path(__file__).parent
    possible = set()
    for line in (here/'quartet-supports.txt').read_text().splitlines():
        keys, indices = [list(map(int, part.split())) for part in line.split('|')]
        check(set(keys) <= set(pairs), 'unknown mask')
        check(all(0 <= k < len(data) for k in indices), 'edge index')
        lower = solve([data[i] for i in indices], base + keys)
        check(lower > Q('0.000003'), 'positive weights')
        possible.update(combinations(sorted(keys), 4))
    excluded = set()
    for block in (here/'quartet-prices.txt').read_text().strip().split('\n\n'):
        header, *raw = [list(map(int, row.split())) for row in block.splitlines()]
        c = {(l, d): dict(zip(header, a, strict=True)) for l, d, *a in raw}
        keys = tuple(sorted(set(header)-set(base)))
        gap, edge = min((value(c, src)-value(c, dst), key) for key, src, dst in data)
        check(gap > 999, ('quartet gap', keys))
        print('separated', keys, 'minimum at', edge)
        excluded.add(keys)
    check(len(possible) == 121 and len(excluded) == 5, 'quartet counts')
    check(possible | excluded == set(combinations(sorted(pairs), 4)), 'coverage')
    check(all(any(set(t) <= set(q) for q in possible) for t in combinations(pairs, 3)),
          'some triple uncovered')
    check(excluded == {tuple(sorted((6, 10, 12, a))) for a in (3, 9, 17, 18, 24)},
          'separating quartets')
    print('balanced 121 quartets and all 84 triples')


def main():
    if len(sys.argv) > 2:
        raise SystemExit('usage: python3 check_drift.py [consistency/feasibility]')
    path = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).resolve().parents[1]
    masks, prices = load_prices(path)
    check_budget()
    data = list(edges(path, masks))
    vals = [(value(prices, src), value(prices, dst), key) for key, src, dst in data]
    drift, key = min((a-b, key) for a, b, key in vals)
    check(len(data) == 3596 and drift > Q('998.83973'), 'edge separation')
    print('minimum', key, drift)
    two_ball(prices, masks)
    bounds(prices, Q('998.83973'), max(a for a, b, k in vals), min(b for a, b, k in vals))
    check_pairs(data, masks)


if __name__ == '__main__':
    main()
