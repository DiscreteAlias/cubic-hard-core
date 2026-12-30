"""Check the turning geometry, the two-ball counts and the sharp continuation."""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run without -O so that all tests execute.")

ORDER = ("04231", "02431", "20431", "03241", "03421")
O = (0, 0, 0)
X, Y, Z = FRAME = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def add(a, b):
    return tuple(i + j for i, j in zip(a, b))


def mul(t, a):
    return tuple(t * i for i in a)


def sub(a, b):
    return add(a, mul(-1, b))


def norm(a):
    return sum(map(abs, a))


def directions(frame):
    x, y, z = frame
    return x, y, mul(-1, y), z, mul(-1, z)


D = directions(FRAME)
STEPS = D + (mul(-1, X),)


def neighbors(a):
    return {add(a, b) for b in STEPS}


def signed(i, j, z):
    return mul(-1, z) if (32262998 >> (5 * i + j)) & 1 else z


def advance(frame, i, j):
    x, y, z = frame
    if not j:
        return frame
    return directions(frame)[j], x, signed(i, j, z if j < 3 else y)


def invert(frame, i, j):
    x, y, z = frame
    if not j:
        return frame
    a = x if j % 2 else mul(-1, x)
    b = signed(i, j, z)
    return (y, a, b) if j < 3 else (y, b, a)


def deleted(pos, frame, i, j):
    first = ORDER[i].split(str(j))[0]
    return {pos, sub(pos, frame[0])} | {
        add(pos, directions(frame)[int(t)]) for t in first
    }


def history(word, extend=False):
    """Work backwards from the source. Include the earlier back neighbors."""
    frame, pos = FRAME, O
    path, gone = {O}, set()
    for i, j in reversed(list(zip(word, word[1:]))):
        pos = sub(pos, frame[0])
        prev = invert(frame, i, j)
        assert advance(prev, i, j) == frame
        frame = prev
        block = deleted(pos, frame, i, j)
        if block & path:
            return None
        gone.update(block)
        path.add(pos)
    if extend:
        assert word[0] == 0
        for _ in range(10):
            pos = sub(pos, frame[0])
            if pos in path:
                return None
            gone.add(pos)
    return gone


SHELL = tuple(sorted(set().union(*(neighbors(e) for e in D)) - {O}))
assert len(SHELL) == 17


def bits(points):
    return sum(1 << k for k, p in enumerate(SHELL) if p in points)


def points(mask):
    return {p for k, p in enumerate(SHELL) if mask >> k & 1}


TOUCH = [bits(neighbors(e)) for e in D]
A = bits({sub(Z, X), sub(Z, Y), mul(2, Z), add(Z, Y)})
z = mul(-2, Y)
B = A | bits({z})
TRIPLE = A & ~bits({sub(Z, Y)})
PAIRS = {u for u in range(1 << 17) if u & TRIPLE == u and u.bit_count() == 2}


def claimed(l, h):
    """Maximal visible masks in the table, before any further omissions."""
    candidates = set().union(*(neighbors(e) for i, e in enumerate(D) if i != h))
    rear = [sub(e, X) for e in D]
    front = candidates - set(rear)
    if l == 1:
        return {bits(front)}
    if l == 2 and h != 2:
        return {bits(front | (candidates & {rear[4]}))}
    side = front | (candidates & {rear[3], rear[4]})
    if l == h == 2:
        return {bits(side), bits((side | {rear[1]}) - {sub(X, Y)})}
    return {bits(side)}


def classify():
    outer = defaultdict(set)
    witnesses = {}
    for word in product(range(5), repeat=5):
        l = word[-1]
        if l == 0:
            continue
        gone = history(word)
        if gone is None:
            continue
        for h in range(5):
            present = set(D) - {D[h]}
            if gone & present:
                continue
            possible = set().union(*(neighbors(e) for e in present)) - {O}
            mask = bits(possible - gone)
            outer[l, h].add(mask)
            if word[0] or (l, h, mask) in witnesses or mask not in claimed(l, h):
                continue
            blocked = history(word, True)
            if blocked is None or blocked & (present | points(mask)):
                continue
            # Append a ray after every possible second step, all at once.
            rays = {add(p, mul(t, e)) for e in present
                    for p in points(mask) & neighbors(e) for t in range(1, 11)}
            if blocked & rays:
                continue
            assert all(norm(p) > 2 for p in rays)
            witnesses.setdefault((l, h, mask), word)
    for l, h in product(range(1, 5), range(5)):
        masks = outer[l, h]
        maximal = {m for m in masks if not any(m != n and m | n == n for n in masks)}
        assert maximal == claimed(l, h)
        for m in maximal:
            assert (l, h, m) in witnesses
    assert len(witnesses) == 21
    print("Maximal masks with past and continuation checked", len(witnesses))


def read_coefficients():
    file = (Path(sys.argv[1]) if len(sys.argv) > 1 else
            Path(__file__).resolve().parents[3] / "feasibility" / "drift.txt")
    data = file.read_bytes()
    assert sha256(data).hexdigest() == "5d2786ffa3537794a7d750d8714932907a5b6fbdc245b7d8270aa8904051baa0"
    keys, *rows = [list(map(int, row.split())) for row in data.splitlines()]
    return {(l, d): [sum(c for k, c in zip(keys, row, strict=True) if k & s == k)
                     for s in range(32)] for l, d, *row in rows}


def subsets(full):
    mask = full
    while True:
        yield mask
        if not mask:
            return
        mask = (mask - 1) & full


def destinations(l, h):
    """Map bits of the source shell into each child's own frame."""
    maps = {}
    for j in range(1, 5):
        if j == h:
            continue
        frame = advance(FRAME, l, j)
        lookup = {}
        for m in range(32):
            offsets = {add(D[j], e) for i, e in enumerate(directions(frame)) if m >> i & 1}
            assert len(offsets) == m.bit_count() and offsets <= set(SHELL)
            lookup[bits(offsets)] = m
        maps[j] = lookup
    return maps


def high(j, m):
    return 0 < m.bit_count() <= 3 and not (
        m.bit_count() == 3 and ((j == 1 and m & 1) or (j == 3 and m & 8)))


def counts(coeff):
    coverage = [bits(set().union(*(neighbors(e) for i, e in enumerate(D) if s >> i & 1)))
                for s in range(32)]
    total, pairs, per_turn = 0, Counter(), defaultdict(set)
    exceptional = {}
    planar = {}
    for j in range(1, 5):
        for m in range(32):
            if high(j, m):
                values = coeff.get((j, m.bit_count()), [0] * 32)
                expected = 17868 if j == 3 and m.bit_count() == 3 else 0
                assert all(values[s] == expected for s in subsets(m))
    for l, h in product(range(1, 5), range(5)):
        table = destinations(l, h)
        seen = set()
        exits = 31 ^ (1 << h)
        # First term has occupied center. The second possibility with empty
        # exit mask has vacant center and occurs in the list of subsets.
        rows = [(0, coeff[l, 4][0])] + [(coverage[s], coeff[l, 4][s]) for s in subsets(exits)]
        for top in sorted(claimed(l, h)):
            for u in subsets(top):
                if u in seen:
                    continue
                seen.add(u)
                n, d = 0, 0
                for cover, value in rows:
                    count = 1 << (u & ~cover).bit_count()
                    n += value * count
                    d += count
                if (l, h) == (3, 1):
                    exceptional[u] = (n, d)
                if (l, h) == (2, 3):
                    planar[u] = (n, d)
                if (l, h, u) != (3, 1, A):
                    assert n + 184374 * d < 0
                if h != 1 and (l, h, u) != (2, 3, 0):
                    assert n + 185581 * d < 0
                if h != 3 and (u & TOUCH[3]).bit_count() <= 2:
                    if (l, h) != (3, 1) or u not in PAIRS:
                        assert n + 193100 * d < 0
                for j, lookup in table.items():
                    m = lookup[u & TOUCH[j]]
                    if high(j, m):
                        pairs[l, j] += 1
                        per_turn[l, j].add((h, m))
        total += len(seen)
    assert total == 204800 and sum(pairs.values()) == 484096
    assert sum(map(len, per_turn.values())) == 1012
    print("Labelled source shells", total)
    print("Shell and turning step pairs", sum(pairs.values()))
    print("Projected pairs by incoming symbol (rows) and turn (columns)")
    for l in range(1, 5):
        print(*(len(per_turn[l, j]) for j in range(1, 5)))
        for j in range(1, 5):
            for h in range(5):
                if j == h:
                    continue
                rear = ((j == 1 and l == h == 2) or
                        (j == 3 and (l in (3, 4) or l == h == 2)) or
                        (j == 4 and l in (2, 3, 4)))
                expected = {m for m in range(1, 32) if high(j, m) and (rear or not m & 4)}
                assert expected == {m for hole, m in per_turn[l, j] if hole == h}
    print("Projected pairs", sum(map(len, per_turn.values())))
    assert exceptional[A] == (-22110786, 120)
    assert exceptional[B] == (-37660351, 204)
    print("Numerator and count at A and A with z", exceptional[A], exceptional[B])
    return exceptional, planar


def pairing(table, planar):
    excess = {u: n + 184294 * d for u, (n, d) in table.items()}
    assert excess[A] == 4494
    extra = max(e + 31 * excess[A] for u, e in excess.items()
                if u & A == A and u not in (A, B))
    assert extra == -286282
    shell = points(next(iter(claimed(3, 1))))
    third = {v for a in points(A) for v in neighbors(a) if norm(v) == 3}
    checks = []
    for v in third:
        b = 6 - len(neighbors(v) & shell)
        checks.append((1 << b) * excess[A] + excess[A & ~bits(neighbors(v))])
    assert len(checks) == 12 and max(checks) == -48386
    print("Largest paired excess, extra shell site and third-shell site", extra, max(checks))

    # j = 1 or 4. Designate one physical extra x touching the destination.
    # When another extra y exists, divide the excess between the two maps.
    for j, rows, core, cutoff, primary, secondary in (
            (1, planar, 0, 185581, 6752, 142),
            (4, table, A, 184374, 13000, 1094)):
        loss = {u: -(n + cutoff * d) for u, (n, d) in rows.items()}
        assert -loss[core] == primary + secondary
        special = 0
        for u, cost in loss.items():
            if u == core or u & core != core:
                continue
            assert cost >= 31 * secondary
            if u & TOUCH[j]:
                present = set(D) - {D[3 if j == 1 else 1]}
                for x in points(u & TOUCH[j]):
                    if len(neighbors(x) & present) == 2:
                        assert cost >= 15 * (primary + secondary)
                    else:
                        assert cost >= 31 * primary
                        if (u ^ core).bit_count() > 1:
                            assert cost >= 31 * (primary + secondary)
        assert rows[core] == ((-3147983, 17) if j == 1 else (-22110786, 120))
        for x in points(next(iter(claimed(2, 3) if j == 1 else claimed(3, 1))) & TOUCH[j]):
            u = core | bits({x})
            present = set(D) - {D[3 if j == 1 else 1]}
            b = 6 - len(neighbors(x) & present)
            if b == 5:
                assert rows[u] == ((-5035110, 26) if j == 1 else (-35089126, 188))
                special += 1
            else:
                assert b == 4 and loss[u] >= 15 * (primary + secondary)
        assert special == (2 if j == 1 else 3)
        if j == 4:
            for v in third:
                assert loss[A & ~bits(neighbors(v))] >= 32 * secondary
        print("Checked charges at turn", j, "with split", primary, secondary)

    # j = 3 with at most two children, one designated third-shell attachment.
    loss = {u: -(n + 193100 * d) for u, (n, d) in table.items()
            if (u & TOUCH[3]).bit_count() <= 2}
    for core in PAIRS:
        assert table[core] == (-8487518, 44) and loss[core] == -8882
        for u, cost in loss.items():
            if u != core and u & core == core:
                assert cost >= 31 * 182
        for v in {p for a in points(core) for p in neighbors(a) if norm(p) == 3}:
            reduced = core & ~bits(neighbors(v))
            assert loss[reduced] >= 32 * 8700
            if not reduced:
                assert loss[reduced] >= 32 * 8882
            else:
                assert table[reduced] == (-5299372, 26)
    print("Checked turn 3 at all three pairs with split 8700 182")


def verify_witness(j, core_mask, start_ornaments):
    """Directly run the prescribed walk through an induced truncated example."""
    f = D[j]
    if j == 1:
        l, h = 2, 3
        word = [0] * 13 + [2]
        past = [sub(mul(-k, Y), X) for k in range(13, -1, -1)] + [O]
    else:
        l, h = 3, 1
        word = [0] * 12 + [4, 3]
        start = sub(mul(-1, X), Y)
        past = [add(start, mul(k, Z)) for k in range(12, -1, -1)] + [mul(-1, X), O]
    gone = history(word)
    base = {O} | (set(D) - {D[h]}) | points(core_mask)
    assert gone is not None and set(past[:-1]) <= gone and not gone & base
    for n in range(3, 17):
        graph = set(base)
        leaf_sets = {}
        for k in range(start_ornaments, n + 1):
            v = mul(k, f)
            graph.add(v)
            if (k - start_ornaments) % 2 == 0:
                dirs = set(STEPS) - {f, mul(-1, f)}
                if j == 2 and k == 2:
                    dirs.remove(Z)
                leaf_sets[v] = {add(v, e) for e in dirs}
                graph.update(leaf_sets[v])
        assert not graph & gone
        for k in range(start_ornaments, n + 1):
            v = mul(k, f)
            spine = {mul(k-1, f)}
            if k < n:
                spine.add(mul(k+1, f))
            leaves = leaf_sets.get(v, set())
            assert neighbors(v) & graph == spine | leaves
            assert all(neighbors(a) & graph == {v} for a in leaves)
        # Delete the graph root, whose first choice is the first tail edge.
        current = (graph | set(past)) - {past[0]}
        frame = FRAME
        for i, step in reversed(list(zip(word, word[1:]))):
            frame = invert(frame, i, step)
        assert frame[0] == sub(past[1], past[0])
        for pos, nxt, i, step in zip(past[1:-1], past[2:], word[:-1], word[1:], strict=True):
            assert pos in current and nxt in current
            assert add(pos, directions(frame)[step]) == nxt
            current -= deleted(pos, frame, i, step)
            frame = advance(frame, i, step)
        assert frame == FRAME and current == graph
        assert neighbors(O) & graph == set(D) - {D[h]}
        assert bits(graph) == core_mask | bits({mul(2, f)})
        pos, i = O, l
        for k in range(1, n + 1):
            step = j if k == 1 else 0
            nxt = mul(k, f)
            assert nxt in current and add(pos, directions(frame)[step]) == nxt
            current -= deleted(pos, frame, i, step)
            frame = advance(frame, i, step)
            if k == 1:
                assert len(neighbors(nxt) & current) == (2 if j in (2, 3) else 1)
            pos, i = nxt, step
    print("Induced witness checked for turn", j, "through length", n)


def exact_thresholds():
    # r = (sqrt(1025)-31)/32 solves 16r^2+31r-1 = 0.
    lo, hi = Fraction(63476324197765, 2*10**15), Fraction(63476324197766, 2*10**15)

    def polynomial(r):
        return 16*r*r + 31*r - 1

    assert polynomial(lo) < 0 < polynomial(hi)
    for j, a, b, c, d, left in (
        (1, 3147983, 1887127, 17, 9, "185580.41823877"),
        (2, 22110786, 31099130, 120, 168, "184293.02300276"),
        (3, 8487518, 5299372, 44, 26, "193099.23504900"),
        (4, 22110786, 12978340, 120, 68, "184373.17819328"),
    ):
        def magnitude(r):
            return (a + b*r) / (c + d*r)

        assert b*c > a*d
        assert Fraction(left) < magnitude(lo) < magnitude(hi) < Fraction(left) + Fraction(1, 10**8)
        assert magnitude(lo)/765 > Fraction("240.9059")
        print("Sharp infinite jump at turn", j, "rounded down to 8 places", left)


if __name__ == "__main__":
    classify()
    pairing(*counts(read_coefficients()))
    verify_witness(1, 0, 2)
    verify_witness(2, A, 2)
    verify_witness(3, bits({mul(2, Z), add(Y, Z)}), 3)
    verify_witness(4, A, 2)
    exact_thresholds()
