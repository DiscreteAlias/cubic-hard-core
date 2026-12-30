"""Independent shell, core and scalar tests for the strengthened exemption proof."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

file = (Path(sys.argv[1]) if len(sys.argv) > 1 else
        Path(__file__).resolve().parents[3] / "feasibility" / "drift.txt")
data = file.read_bytes()
assert sha256(data).hexdigest() == "5d2786ffa3537794a7d750d8714932907a5b6fbdc245b7d8270aa8904051baa0"
keys, *rows = [list(map(int, line.split())) for line in data.splitlines()]
v = {i: [sum(c for mask, c in zip(keys, coeff, strict=True) if mask & m == mask)
         for m in range(32)] for i, d, *coeff in rows if i and d == 4}
assert set(v) == {1, 2, 3, 4}
q = 184320
Q = F(9994, 10000)
c = F(23, 20)

O = (0, 0, 0)
X, Y, y, Z, W, back = steps = ((1, 0, 0), (0, 1, 0), (0, -1, 0),
                               (0, 0, 1), (0, 0, -1), (-1, 0, 0))
b, z, t = (0, -1, 1), (0, -2, 0), (0, -2, 1)
A = frozenset({(-1, 0, 1), b, (0, 0, 2), (0, 1, 1)})


@cache
def neighbors(u):
    return frozenset(tuple(i+j for i, j in zip(u, d)) for d in steps)


def mask(sites):
    return sum(1 << i for i, u in enumerate(steps[:5]) if u in sites)


def subsets(sites):
    for size in range(len(sites)+1):
        yield from combinations(sites, size)


@cache
def tally(profile, available):
    """Return D and four excesses. Branch on one shell spin at a time."""
    if profile:
        rest, banned = profile[:-1], profile[-1]
        vacant = tally(rest, available)
        occupied = tally(rest, available & ~banned)
        return tuple(a+b for a, b in zip(vacant, occupied, strict=True))
    # Center occupied once. With it vacant every available exit subset works.
    states = [0] + [m for m in range(32) if m & available == m]
    return (len(states), *(sum(v[i][m]+q for m in states) for i in range(1, 5)))


def shell():
    exceptions, total = [], 0
    for h in steps[:5]:
        arms = set(steps[:5]) - {h}
        visible = set().union(*(neighbors(a) for a in arms)) - {O}
        contact = {p: mask(neighbors(p) & arms) for p in visible}
        sizes = Counter(contact.values())
        assert all(k.bit_count() in (1, 2) for k in sizes)
        for ns in product(*(range(k+1) for k in sizes.values())):
            profile = tuple(sorted(a for a, n in zip(sizes, ns) for _ in range(n)))
            d, *excess = tally(profile, mask(arms))
            total += 1
            for i, e in enumerate(excess, 1):
                if e >= 0:
                    exceptions.append((i, h, profile, d, e))
    assert total == 22528
    assert exceptions == [(3, Y, (8, 8, 8, 12), 120, 7614)]
    print(total, "profiles x 4 symbols. Only nonnegative excess", exceptions[0])

    arms = {X, y, Z, W}
    possible = set().union(*(neighbors(a) for a in arms)) - {O}
    contact = {p: mask(neighbors(p) & arms) for p in possible}
    assert {p for p in possible if contact[p] in (8, 12)} == A
    assert {p for p in possible if contact[p] == 4} == {z, (-1, -1, 0)}

    def loss(sites):
        return -tally(tuple(sorted(contact[a] for a in sites)), mask(arms))[3]

    extras = possible - A - {(-1, -1, 0)}  # grandparent absent on a turn
    m = min(loss(A.union(B)) for B in subsets(extras) if set(B)-{z})
    assert m == 421176 > 31 * 7614
    assert loss(A | {z}) == 59071
    third = {u for a in A for u in neighbors(a) if sum(map(abs, u)) == 3}
    cost = {u: F(loss(A-neighbors(u)), 2**(6-len(neighbors(u) & possible))) for u in third}
    assert len(cost) == 12 and cost.pop(t) == F(118210, 16)
    assert min(cost.values()) == F(157263, 16) > 7614
    assert F(59071, 31) + F(118210, 16) > 7614
    print("Extra and third-neighbor minima", F(m, 31), min(cost.values()))
    print("Simultaneous z and t cost", F(59071, 31) + F(118210, 16))


@cache
def counts(g, node, port):
    """Counts with the port vacant and occupied, in the induced core."""
    d, occupied, score = [0, 0], [0, 0], [0, 0]
    for selected in subsets(g):
        if any(w in neighbors(u) for u, w in combinations(selected, 2)):
            continue
        k = int(port in selected)
        d[k] += 1
        occupied[k] += int(node in selected)
        score[k] += v[3][mask(selected)]
    return d, occupied, score


def histories(g, node, port, first=None):
    if node == port:
        yield ((node, g),)
        return
    exits = g & neighbors(node)
    orders = [first] if first else permutations(exits)
    for order in orders:
        assert set(order) == exits
        remaining = g - {node}
        for w in order:
            for tail in histories(remaining, w, port):
                yield ((node, g),) + tail
            remaining = remaining - {w}


def core(port):
    if port in (z, t):
        g = A | {O, X, y, Z, W, port}
        first = (X, Z, y, W)
        paths = {(O, y, z), (O, Z, b, y, z)} if port == z else {(O, y, b, t), (O, Z, b, t)}
        d, _, score = counts(g, O, port)
        assert d == [120, 84 if port == z else 80]
        assert score == [-22110786, -15549565 if port == z else -14863810]
    else:
        # The lone visible corner. The orientation of the two leaves is immaterial.
        assert port == b
        g, first = frozenset({O, X, y, Z, W, port}), None
        paths = {(O, y, b), (O, Z, b)}

    by_path = defaultdict(set)
    for history in histories(g, O, port, first):
        path = tuple(node for node, _ in history)
        by_path[path].add(history)
        if port in (z, t):
            for node, region in history[1:-1]:
                exits = region & neighbors(node)
                if len(exits) == 4:
                    assert node == Z
                    assert {a for a in exits if neighbors(a) & (region-{node})} == {b}
            assert not (history[-1][1] & neighbors(port))
    assert set(by_path) == paths

    for s in range(9):
        def occupation(node, region):
            (d0, d1), (n0, n1), _ = counts(region, node, port)
            return F(n0+s*n1, d0+s*d1)

        p = occupation(O, g)
        if port == z:
            assert p == F(4*(1+s), 30+21*s)
            target = F(36*(1+s), (30+21*s)*(26+17*s))
        elif port == t:
            assert p == F(2+s, 15+10*s)
            target = F(1+s, (3+2*s)*(13+9*s))
        else:
            assert p == F(1+s, 17+5*s)
            target = F(3*s, (17+5*s)*(4+s))
        if port != b:
            products = [{prod(occupation(*a) for a in h[:-1]) for h in histories_here}
                        for histories_here in by_path.values()]
            assert all(len(w) == 1 for w in products)
            assert sum(next(iter(w)) for w in products) == target
        else:
            products = defaultdict(set)
            for path, routes in by_path.items():
                for h in routes:
                    sibling = Z if path[1] == y else y
                    early = sibling in h[-1][1]
                    assert occupation(*h[1]) == (F(2, 4+s) if early else F(1, 2+s))
                    assert occupation(*h[2]) == F(s, (2 if early else 1)+s)
                    products[early].add(prod(occupation(*a) for a in h))
            assert set(products) == {False, True} and all(len(w) == 1 for w in products.values())
            assert sum(next(iter(w)) for w in products.values()) == target
    print("Two paths to", port, "verified at 9 fugacities")


def scalar():
    for bound, source, reward, weight in (
        (F(7614, 59071), lambda s: 4*(1+s)/(30+21*s), 3, F(3, 65)),
        (F(7614, 118210), lambda s: (2+s)/(15+10*s), 5, F(1, 39)),
    ):
        u = F(15, 100)
        for s in (F(0), bound):
            assert source(s) >= F(13, 100) and (1-source(s))*(1+u+u*u/2) > 1
        assert reward*F(65, 100)*weight < Q**4 / 10

    u = F(96, 1000)
    assert F(17, 277) > F(6, 100) and 1+u+u*u/2 > F(11, 10)
    assert 40*9994**6147 < 10000**6147

    # F(R) is the degree-four polynomial in README.md. Interpolate the
    # transformed polynomial at five arguments using exact forward differences.
    def transformed(w, a, b, overlap):
        r = (a+b*w)/(1+w)
        n, A, D = 1+r, 17+5*r, 4+r
        h = F(17, 40)*n*(2*A+n)-F(3, 125)*A*A
        if overlap:
            k = F(13, 5)*r*n
        else:
            k = F(8, 5)*r*n + F(7, 48)*(1-r)*(1+10*r+r*r)
        return (1+w)**4*(Q**3*h*D*n - 3*c**(1+overlap)*A*k)

    for a, d, overlap in ((F(0), F(1, 2), False), (F(1, 2), F(1), False),
                          (F(0), F(1, 5), True)):
        coeff = [F(0)]*5
        values = [transformed(w, a, d, overlap) for w in range(5)]
        basis = [F(1)]  # binomial(w,j)
        for j in range(5):
            for i, u in enumerate(basis):
                coeff[i] += values[0]*u
            values = [v-u for u, v in zip(values, values[1:])]
            basis = [(v-j*u)/(j+1) for u, v in zip(basis+[F(0)], [F(0)]+basis)]
        assert min(coeff) > 0
        print("Power coefficients rounded down", a, d, "reward", c**(1+overlap),
              [v.numerator//v.denominator for v in coeff])


if __name__ == "__main__":
    shell()
    for port in (z, t, b):
        core(port)
    scalar()
    print("Core tests PASS")
