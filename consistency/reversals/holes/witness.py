"""Exact checks of two one-hole crossings at turn 2. Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import prod

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def dist(p, q=(0, 0, 0)):
    return sum(abs(x - y) for x, y in zip(p, q))


def shell(k):
    return [p for p in product(range(-k, k+1), repeat=3) if dist(p) == k]


def select(points, bits):
    return [p for j, p in enumerate(points) if bits >> j & 1]


def blocks(points, opposite):
    """For each subset of points, the mask of its neighbors in opposite."""
    result = [0]
    for p in points:
        adj = sum(1 << i for i, q in enumerate(opposite) if dist(p, q) == 1)
        result += [b | adj for b in result]
    return result


# Source coordinates. FIRST and D are in symbol order at their own centers.
X, Y, C, Z, mZ = FIRST = [(1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1)]
D = [(0,-2,0), (1,-1,0), (-1,-1,0), (0,-1,-1), (0,-1,1)]
R = [p for p in shell(2) if p not in D and p[0] != -2]
U = [p for p in shell(3) if any(dist(p, d) == 1 for d in D)]
W = [p for p in shell(3) if p not in U and any(dist(p, r) == 1 for r in R)]
H = [p for p in shell(4) if any(dist(p, u) == 1 for u in U)]
assert list(map(len, (R, U, W, H))) == [12, 13, 24, 25]
assert R[3] == (0,0,-2) and W[14] == (0,3,0)
MASKS = [0,1,2,4,8,16,3,6,9,10,12,17,18,20,24]
SOURCE = [-219523,40123,-42438,-7433,26905,-43730,0,-302617,7121,
          242274,0,-90145,108127,321481,-245032]


def verify(u, w, t, leaves=(), *, pins=True):
    even = D + R[:3] + R[4:]
    active, other, outer = select(U, u), select(W, w), select(H, t)
    odd = FIRST + active + other
    assert len(even) == len(set(even)) == 16
    assert all(dist(f) == 5 for f in leaves)
    assert all(dist(a, b) != 1 for a in outer for b in other)
    if pins:
        # The path after the turn has no chords. Its extension meets only 3Y.
        path = [C, D[4], Z, (0,1,1), Y, (0,2,0), W[14]]
        graph = even + odd + outer + list(leaves)
        assert set(path) <= set(graph) - {X, mZ}
        for i, j in combinations(range(len(path)), 2):
            assert (dist(path[i], path[j]) == 1) == (j == i+1)
        for k in range(4, 7):
            contacts = [p for p in graph if dist(p, (0,k,0)) == 1]
            assert contacts == ([W[14]] if k == 4 else [])

    # Fix occupied U sites and fifth-shell leaves, then sum over H.
    bans = blocks(active, outer)
    leaf_bans = blocks(leaves, outer)
    fixed = [sum(1 << (len(outer) - (b | f).bit_count()) for f in leaf_bans)
             for b in bans]
    size = len(fixed)

    def table(on=0, off=0):
        """Counts indexed by the available, rather than occupied, U subset."""
        counts = [k if i & (on | off) == on else 0 for i, k in enumerate(fixed)]
        step = 1
        while step < size:
            for start in range(0, size, 2*step):
                for i in range(start, start+step):
                    counts[i+step] += counts[i]
            step *= 2
        return counts

    plain = table()

    def free_u(a):
        return (a >> 5) & (size - 1)

    def free_w(a):
        return (a >> (5 + len(active))).bit_count()

    # Enumerate the 16 even sites of the source second shell. Each available
    # W site contributes two choices. X and -Z disappear upon taking exit 2.
    source, child = Counter(), Counter()
    all_odd = (1 << len(odd)) - 1
    for mask, banned in enumerate(blocks(even, odd)):
        a = all_odd ^ banned
        source[a & 31] += plain[free_u(a)] << free_w(a)
        child[mask & 31, a & ~17] += 1
    total0 = sum(k * (1 + (1 << m.bit_count())) for m, k in source.items())
    num0 = sum(k * (1 << (m ^ r).bit_count()) * c
               for m, k in source.items() for r, c in zip(MASKS, SOURCE)
               if m & r == r)
    num0 += sum(source.values()) * SOURCE[0]  # Source occupied.
    v0 = F(num0, total0)
    assert v0 < -145000

    # Child center C vacant. M[0] also counts configurations with C occupied.
    M = Counter()
    for (d, a), k in child.items():
        assert bool(a & 4) == (d == 0)
        M[d] += (k * plain[free_u(a)]) << ((a & 27).bit_count() + free_w(a))
    total = sum(M.values()) + M[0]
    p = F(M[0], total)
    ma, mb = (sum(k for d, k in M.items() if d & b) for b in (2, 8))
    v = -200206 + F(994072*ma - 483356*mb, total)
    assert v > 0
    order = [2, 0, 4, 3, 1]
    E = [sum(k for d, k in M.items() if all(not (d >> i & 1) for i in order[:j]))
         for j in range(6)]
    pi = [1 - F(b, a) for a, b in zip(E, E[1:])]
    assert p / (1-p) == prod(1-r for r in pi)
    score = p * sum(pi)
    print("U W H, leaves", u, w, t, leaves)
    print("source V, target V", v0, v)
    print("target count, vacancy counts", total, E)
    print("p, ordered probabilities", p, *pi)
    print("score (decimal)", float(score))
    if not pins:
        return E, score

    @cache
    def distribution(d_on, d_off, first_on):
        result = Counter()
        for (d, a), k in child.items():
            if d & (d_on | d_off) == d_on and a & first_on == first_on:
                free = (a & 31) & ~first_on
                result[free_u(a)] += k << (free.bit_count() + free_w(a))
        return result

    def mass(d_on=0, d_off=0, odd_on=(), odd_off=()):
        on = sum(1 << odd.index(x) for x in odd_on)
        off = sum(1 << odd.index(x) for x in odd_off)
        assert not on & off and not d_on & d_off and not off & 31
        assert (on | off) < size << 5
        a = table(on >> 5, off >> 5)
        return sum(k * a[f] for f, k in distribution(d_on, d_off, on & 31).items())

    assert mass() == total
    qu, qs = (mass(1, odd_on=[v]) for v in (U[10], U[7]))
    assert 17*qu >= 2*qs
    print("pair masses", qu, qs)
    if u == 8191:
        x = U[0]
        assert [d for d in D if dist(d, x) == 1] == [D[2]]
        free = sum(dist(x, v) == 1 for v in even + outer) - 1
        far = [p for p in U + [Z] if dist(p, x) == 4]
        assert free == 1 and len(far) == 10
        ratios = {}
        for a, b in combinations(far, 2):
            r = F(mass(0, 4, [x, a, b]), mass(0, 4, [a, b], [x]))
            assert F(1, 2**free) <= r <= F(32, 33)**free
            ratios[a, b] = r
        print("original odds", ratios[U[6], U[10]])
        print("range for all 45 pairs", min(ratios.values()), max(ratios.values()))
    return E, score


def ray(u, w, t, leaves, lower, uniform):
    assert w & (1 << 14)
    a, score = verify(u, w, t, leaves)
    assert lower < score < lower + F(1, 10**8)
    b, _ = verify(u, w ^ (1 << 14), t, leaves, pins=False)

    # Compare the score with 'uniform' for every nonnegative ray weight r.
    # Each of the six affine factors draws a constant or a linear term.
    coefficients = [0] * 7
    for bits in product((0, 1), repeat=6):
        j = sum(bits)
        terms = [(a, b)[bit] for bit in bits]
        center = terms[5]
        common = prod(terms[i][i] for i in range(5))
        num = center[5] * sum((row[i] - row[i+1]) * (common // row[i])
                              for i, row in enumerate(terms[:5]))
        den = (center[0] + center[5]) * common
        coefficients[j] += num * uniform.denominator - den * uniform.numerator
    assert min(coefficients) > 0
    print("uniform score above", uniform)


if __name__ == "__main__":
    ray(8191, 350665, 29786712, (), F(24503016, 10**8), F(245019, 10**6))
    ray(3822, 4289231, 8791040, ((0,-2,3),), F(24522360, 10**8), F(245213, 10**6))
