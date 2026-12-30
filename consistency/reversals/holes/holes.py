"""Exact shell classification at (1,5) and one-hole crossing witnesses."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod
import sys

if not __debug__:
    raise RuntimeError("assertions required")

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)


def minus(v):
    return tuple(-t for t in v)


def add(v, w):
    return tuple(x+y for x, y in zip(v, w))


def norm(v):
    return sum(map(abs, v))


def adjacent(v, w):
    return norm(add(v, minus(w))) == 1


def mask(indices):
    return sum(1 << j for j in indices)


def bits(f):
    return (i for i in range(f.bit_length()) if (f >> i) & 1)


steps = X, Y, minus(Y), Z, minus(Z)
directions = steps + (minus(X),)
orders = ['04231', '02431', '20431', '03241', '03421']
shell = [p for p in product(range(-2, 3), repeat=3) if norm(p) == 2 and p[0] >= 0]
assert len(shell) == 13
all_masks = range(1 << len(shell))


def neighbors(u):
    return mask(j for j, v in enumerate(shell) if adjacent(u, v))


child = [neighbors(v) for v in steps]
assert child[4] == mask([1, 3, 5, 9])


def value(taken):
    # The only nonzero coefficients in row (1,5) of drift.txt.
    return (-174476 - 602664*bool(taken & 4) + 607393*bool(taken & 16)
            - 267370*((taken & 9) == 9))


star = []
for taken in range(32):
    blocked = 0
    for i in bits(taken):
        blocked |= child[i]
    star.append((blocked, value(taken)))


def count(free):
    # The center occupied, then all possibilities when the center is vacant.
    den = 1 << free.bit_count()
    num = value(0)*den
    u = v = 0
    for taken, (blocked, val) in enumerate(star):
        ways = 1 << (free & ~blocked).bit_count()
        den += ways
        num += val*ways
        if not taken & 5:
            v += ways
            if taken & 16:
                u += ways
    assert 5000000*u - 2300000*v >= 9*(num+4000*den)
    return num, den


counts = [count(f) for f in all_masks]
levels = -4000, 0


def test(free, required, targets):
    """Levels attainable with these shell sites and some subset of N_ext(required)."""
    assert required & ~free == 0
    outer = sorted({add(shell[j], u) for j in bits(required) for u in directions
                    if norm(add(shell[j], u)) == 3})
    blocked = [0]
    for z in outer:
        nz = neighbors(z)
        blocked += [b | nz for b in blocked]
    passed = set()
    for h in targets:
        # Start at exact occupied sets S, then sum over S subset T.
        a = [counts[free & ~b][0] - h*counts[free & ~b][1] for b in blocked]
        for j in range(len(outer)):
            step = 1 << j
            for base in range(0, len(a), 2*step):
                for t in range(base+step, base+2*step):
                    a[t] += a[t-step]
        if max(a) >= 0:
            passed.add(h)
            if '--witnesses' in sys.argv:
                print(h, format(free, '04x'), [outer[j] for j in bits(a.index(max(a)))])
    return passed


def classify():
    raw = {h: {f for f, (n, d) in enumerate(counts) if n >= h*d} for h in levels}
    assert [len(raw[h]) for h in levels] == [16, 4]
    possible = {h: {f for f in all_masks if any(r & ~f == 0 for r in raw[h])}
                for h in levels}
    assert [len(possible[h]) for h in levels] == [512, 256]
    # First exclude either of two individual sites, with all its outer neighbors.
    for j in (1, 9):
        for f in possible[-4000]:
            if f & (1 << j):
                assert not test(f, 1 << j, [-4000])
    for h in levels:
        possible[h] = {f for f in possible[h] if not f & mask([1, 9])}
    assert [len(possible[h]) for h in levels] == [128, 64]

    # For a physical shell A let R be its intersection with 'selected'.
    # A conditional free set F has F subset A and exactly the same R.
    selected = mask([3, 5, 6, 7, 11])
    yes = {h: set() for h in levels}
    for f in sorted(possible[-4000]):
        for h in test(f, f & selected, [h for h in levels if f in possible[h]]):
            yes[h].add(f)
    for h in levels:
        necessary = {a for a in possible[h] if any(
            not (f & ~a) and (a & selected) == (f & selected) for f in yes[h])}
        assert necessary == yes[h]
    return yes


def check_profiles(yes):
    for h, expected in [(-4000, [32, 16, 2]), (0, [9, 9, 0])]:
        histogram = Counter()
        for f in yes[h]:
            assert mask([0, 2, 8]) & f == mask([0, 2, 8])
            assert (mask([4, 10, 12]) & f).bit_count() >= 2
            if h == 0:
                assert mask([4, 12]) & f == mask([4, 12])
            d = [(f & b).bit_count() for b in child]
            assert d[2] == 3 and max(d) <= 4
            histogram[d[4]] += 1
            if d[4] == 2:
                assert h == -4000
                upper = [3, 3, 3, 2]
            else:
                upper = [4, 4, 3, 3] if h == 0 else [4, 4, 4, 3]
            assert all(u <= v for u, v in zip(sorted(d[:4], reverse=True), upper))
        assert [histogram[k] for k in range(3)] == expected
        assert len(yes[h]) == sum(expected)
        print('level', h, 'physical shells', len(yes[h]), 'split by d4', expected)

    for b, t, c in [([4, 4, 4, 3], 1, Q('.643')),
                    ([3, 3, 3, 2], 2, Q('.643')),
                    ([4, 4, 3, 3], 1, Q('.612'))]:
        q = Q('.54')
        a = sum(b) + t - c
        assert a > 6*t*q
        assert q*((a-t*q)/5)**5 < c*prod(b)
    print('two-step bounds .643 and .612 PASS')


def compatible(word):
    # Work backwards in the frame at the destination of the crossing.
    # Protect the required child star and site 0 of its second shell.
    center = (0, 0, 0)
    frame = X, Y, Z
    needed = {center, *steps, shell[0]}
    for k in range(len(word)-1, 0, -1):
        prev, i = word[k-1], word[k]
        x, y, z = frame
        center = add(center, minus(x))
        if i:
            sign = (32262998 >> (5*prev+i)) & 1
            other = minus(z) if sign else z
            turn_axis = x if i % 2 else minus(x)
            frame = (y, turn_axis, other) if i <= 2 else (y, other, turn_axis)
        u, v, w = frame
        row = u, v, minus(v), w, minus(w)
        order = orders[prev]
        earlier = order[:order.index(str(i))]
        gone = {center, add(center, minus(u))}
        gone.update(add(center, row[int(j)]) for j in earlier)
        if gone & needed:
            return False
        needed.add(center)
        if k == len(word)-1 and prev == 0:
            # Before taking the crossing a straight source has degree five.
            needed.update(add(center, j) for j in row)
    return True


def constructions(visible, pairs, f):
    # Check every crossing choice with rays truncated beyond the attachment.
    a, b = (1, -1, 0), (0, -1, -1)
    six = {(v, 1+u, -w) for u, v, w in (shell[j] for j in bits(f))}
    c, d, e = (-1, 0, -1), (0, 0, -2), (1, 0, -1)
    extra = {(-2, 0, -1), (-1, 0, -2), (0, 0, -3), (1, 0, -2)}
    for hole in visible:
        optional = [i for i in (1, 2) if (hole, i) in pairs]
        for flags in product([False, True], repeat=len(optional)):
            on = dict(zip(optional, flags))
            core = set(steps) | (visible - {hole})
            graph = set(core)
            if (hole, 0) in pairs:
                if hole == (2, 0, 0):
                    graph.update((j, 0, 1) for j in range(2, 7))
                else:
                    graph.update((j, 0, 0) for j in range(3, 7))
            if on.get(1):
                graph.update(six)
                graph.update(extra)
                graph.update((0, j, 0) for j in range(4, 7))
                graph.update(add((0, 4, 0), u) for u in (X, minus(X), Z, minus(Z)))
            if 2 in on:
                graph.update((0, -j, 0) for j in range(3, 7))
                if not on[2]:
                    graph.add((2, -1, 0))
            assert all(norm(u) >= 3 for u in graph-core)
            if 1 in on:
                last = graph - (set(steps) - {Y})
                local = {v for v in last if norm(add(v, minus(Y))) <= 2}
                assert len(local) == (12 if on[1] else 6)
                outside = (extra | {c, d, e}) - {hole} if on[1] else set()
                for u in local | outside:
                    out = {v for v in last-local-outside if adjacent(u, v)}
                    assert out == ({(0, 4, 0)} if u == (0, 3, 0) else set())
                if on[1]:
                    # Sum these at most seven exterior sites explicitly.
                    group = sorted(outside)
                    totals = [[0, 0], [0, 0]]
                    for m in range(1 << len(group)):
                        occupied = {group[j] for j in bits(m)}
                        if any(adjacent(u, v) for u in occupied for v in occupied):
                            continue
                        blocked = set()
                        for u in occupied:
                            assert all(not adjacent(u, v) for v in local-six)
                            blocked.update(j for j in bits(f) if adjacent(
                                u, (shell[j][1], 1+shell[j][0], -shell[j][2])))
                        for k in (0, 1):
                            n, den = counts[f & ~mask(blocked) & ~(k << 12)]
                            totals[k][0] += n
                            totals[k][1] += den
                    (n, den), (m, den0) = totals
                    table = {c: (80707424, 11648, -12086984, 6512),
                             d: (23563620, 12264, -50234904, 6864),
                             e: (8700944, 8832, -43352930, 4948)}
                    assert (n, den, m, den0) == table.get(
                        hole, (9547348, 13576, -69960892, 7608))
                    assert min(Q(n, den), Q(16*n+m, 16*den+den0)) > 368
            if 2 in on:
                at2 = graph - {X, minus(Z)}
                assert {u for u in at2 if adjacent(u, b)} == {minus(Y)}
                nbrs = {u for u in at2 if adjacent(u, a)}
                if on[2]:
                    assert nbrs == {minus(Y)}
                else:
                    z = (2, -1, 0)
                    assert nbrs == {minus(Y), z}
                    assert {v for v in at2 if adjacent(v, z)} <= {a, (2, 0, 0)}


def check_crossings():
    visible = {add(u, v) for u in steps for v in directions if norm(add(u, v)) == 2}
    assert len(visible) == 17
    # The predecessor removes -X. Other already absent neighbors count as removed.
    for prev, order in enumerate(orders):
        for i in range(1, 5):
            turn = steps[i]
            gone = {minus(X)} | {steps[int(j)] for j in order[:order.index(str(i))]}
            lost = {add(v, minus(turn)) for v in gone if v != minus(turn)}
            assert len(lost) >= 2 or (prev, i) == (2, 2)
    # At (2,2) a previous turn was toward minus the prior Y, so this
    # turn is opposite the incoming step at the vertex two edges back.
    assert add(add(minus(X), minus(Y)), X) == minus(Y)
    pairs = set()
    for hole in visible:
        if adjacent(X, hole):
            pairs.add((hole, 0))
        for i in (1, 2):
            if not adjacent(steps[i], hole):
                pairs.add((hole, i))
    assert Counter(i for _, i in pairs) == {0: 5, 1: 12, 2: 12}

    allowed = {w[-2:] for w in product(range(5), repeat=5) if compatible(w+(1,))}
    assert allowed == {(0, 0), (2, 2)}

    # Exit 1 with a decorated ray beyond shell site 12.
    f = mask([0, 2, 4, 8, 10, 12])
    constructions(visible, pairs, f)
    assert Q(*counts[0]) < -4000

    # Exit 2 with a leaf at A. The lower bound is fractional linear in q.
    assert min(-200206 + (497036-483356*q)/(1+(1-q)/2)
               for q in (Q(0), Q(1, 2))) == Q('4080.4')
    assert -200206 + 994072*Q(2, 5) - 483356*Q(1, 2) < -4000
    print('one-hole pairs', len(pairs), 'and crossing bounds PASS')


if __name__ == '__main__':
    check_profiles(classify())
    check_crossings()
