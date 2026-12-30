"""Exact checks for the signed comparisons. Uses only the standard library."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run without -O so the assertions execute.")


def add(a, b):
    return tuple(s+t for s, t in zip(a, b))


def times(n, a):
    return tuple(n*t for t in a)


def sub(a, b):
    return add(a, times(-1, b))


def norm(a):
    return sum(map(abs, a))


O = (0, 0, 0)
X, Y, Z = FRAME = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
D = (X, Y, times(-1, Y), Z, times(-1, Z))
STEPS = D + (times(-1, X),)
ORDER = ("04231", "02431", "20431", "03241", "03421")


def neighbors(a):
    return frozenset(add(a, e) for e in STEPS)


def subsets(vertices):
    for d in range(len(vertices)+1):
        for s in combinations(vertices, d):
            yield frozenset(s)


def constants():
    # Pairwise geometry and the two alternatives for each early corner.
    assert F(16, 9)**3 > F(9, 8)*F(32, 7)
    for h, r in ((F(9, 8), F(1, 33)), (F(1), F(1, 8))):
        den = 16/h+1-r
        assert (1-r)/den <= F(1, 15)
        assert (1+r)/den >= F(1, 15)
    assert F(1, 33)/(17-F(1, 33)) == F(1, 560)
    for m in (1, 2, 3):
        assert (1-F(m-1, 30))*(F(1, 15)+F(m-1, 560)) > F(3, 46)
    M = F(16, 11)
    assert F(59, 2)**2 > 512
    assert 512/(F(59, 2)+M)+M == F(134800, 7491) < 18
    H = F(544, 33)
    for w in (F(1, 2), F(1)):
        assert (18*w+H*(1-w))/(1+w/4) <= F(4552, 297) < F(46, 3)
    assert F(3, 49*5268) == F(1, 86044)
    # 8s^2 + 31s = 2 for the sharp continuation odds s.
    lo, hi = F("0.0634763"), F("0.0634764")
    assert 8*lo**2+31*lo < 2 < 8*hi**2+31*hi
    assert (1+lo)/(4+2*lo) > F("0.25769")
    assert (1+hi)/(3+hi) < F(3, 8)
    print("Rational comparisons PASS")


def finite(star, extra, field, stats):
    """Full order test by splitting the root order before and after i.

    The source is always vacant. Sum over the even sublattice, then count
    independent subsets of the unblocked negative sites by powers of two.
    No normalization is needed since the inequalities are homogeneous.
    """
    star = frozenset(star)
    vertices = star | frozenset(extra)
    assert O not in vertices and neighbors(O) & vertices == star
    even = frozenset(v for v in vertices if not norm(v) % 2)
    odd = vertices-even
    weights = vertices if field is None else frozenset([field])
    rows = []
    for occupied in subsets(even):
        allowed = odd - frozenset().union(*(neighbors(u) for u in occupied))
        rows.append((occupied, allowed, 2*len(occupied & weights)))

    @cache
    def data(gone):
        z = twice = 0
        for occupied, allowed, base in rows:
            if gone & occupied:
                continue
            free = allowed - gone
            count = 1 << len(free)
            z += count
            twice += count*(base-len(free & weights))
        return z, F(twice, 2*z)

    def g(gone, x):
        z, d = data(gone)
        zv, dv = data(gone | {x})
        return F(zv, z)*(d-dv)

    exits = {i: neighbors(i) & vertices for i in star}
    visible = frozenset().union(*exits.values())
    stats["fields"] += 1
    for i in sorted(star):
        if not 1 <= len(exits[i]) <= 3:
            continue
        rivals = {k: next(iter(exits[i] & exits[k])) for k in star-{i}
                  if exits[i] & exits[k]}
        if not rivals:
            continue
        assert len(set(rivals.values())) == len(rivals)
        for before in subsets(star-{i}):
            after = star-before-{i}
            J = before
            H = before | {i}
            p = 1-F(data(H)[0], data(J)[0])
            ai = data(H)[1]-data(J)[1]
            left = data(J)[1]-data(frozenset())[1]
            right = data(star)[1]-data(H)[1]
            assert min(ai, left, right) >= 0
            L = [x for k, x in rivals.items() if k in before]
            R = [x for k, x in rivals.items() if k in after]
            if len(L) == 3 or len(R) == 3:
                stats["three"] += 1

            for k, x in rivals.items():
                if k in before and len(exits[k]) == 5:
                    xgone = J | {x}
                    h = 16*F(data(J | exits[k])[0], data(xgone)[0])
                    b = 32*(F(data(J)[0], data(xgone)[0])-1)
                    assert h*b >= F(16, 9)**3
                    stats["dyads"] += 1

            gg = {x: g(H, x) for x in R}
            assert sum(gg.values()) <= 18*right
            for x in R:
                q = 1-F(data(H | {x})[0], data(H)[0])
                r = 1-F(data(star | {x})[0], data(star)[0])
                assert q <= 16*r/(17-r) <= F(16, 33)
                assert gg[x] <= 16*g(star, x)/(17-r)+q*right
                assert gg[x] <= (16+q)*right

            for order in permutations(sorted(exits[i])):
                gone = H
                f = {}
                for x in order:
                    d = data(gone)[1]
                    gone = gone | {x}
                    f[x] = p*(d-data(gone)[1])
                assert min(f.values()) >= 0 and sum(f.values()) <= ai
                fl, fr = sum(f[x] for x in L), sum(f[x] for x in R)
                for x in L:
                    r = 1-F(data(J | {x})[0], data(J)[0])
                    assert g(J, x) >= f[x]+r*ai
                assert 46*left >= 3*fl and 46*right >= 3*fr
                if len(visible) == 2:
                    # Without infinite continuation, r >= 1/33 gives 17/49.
                    assert 49*(left+right) >= 17*(fl+fr)
                    stats["two"] += 1
                stats["orders"] += 1


def cases():
    stats = Counter()
    graphs = 0

    def test(star, extra, marks):
        nonlocal graphs
        graphs += 1
        for field in marks:
            finite(star, extra, field, stats)

    # All induced four-child stars of this shape inside the box.
    star = frozenset((X, times(-1, X), Y, Z))
    box = frozenset(product((-1, 0, 1), (0, 1), (0, 1)))
    for extra in subsets(box-star-{O}):
        test(star, extra, [None, *sorted(extra)])

    # Every two-site shell with a square. Put a marked tip beyond one corner.
    for hole in D:
        star = frozenset(D)-{hole}
        shell = frozenset().union(*(neighbors(u) for u in star))-{O}
        for x, y in combinations(sorted(shell), 2):
            shared = [z for z in (x, y) if len(star & neighbors(z)) == 2]
            if shared:
                z = shared[0]
                tip = add(z, min(neighbors(z) & star))
                test(star, {x, y, tip}, [tip])

    # Realize every combination of the three dyads and fourth exterior slot.
    star = frozenset([X, Y, Z, times(-1, Y)])
    x = add(X, Z)
    for outer in subsets(neighbors(x)-{X, Z}):
        extra = (neighbors(Z)-{O}) | outer
        test(star, extra, [None, *sorted(outer)])

    # Force simultaneous three-corner charges, including overlapping surroundings.
    corners = frozenset(add(X, e) for e in star-{X})
    tips = frozenset(add(x, X) for x in corners)
    for outer in subsets(tips):
        test(star, corners | outer, [None, *sorted(outer)])
    assert min(stats[key] for key in ("three", "dyads", "two")) > 0
    print("Induced test cases", graphs)
    print("Graph/field pairs", stats["fields"], "prefix and exit orders", stats["orders"])
    print("Two-site orders", stats["two"], "dyad tests", stats["dyads"],
          "three-rival prefixes", stats["three"])


def dirs(frame):
    x, y, z = frame
    return x, y, times(-1, y), z, times(-1, z)


def advance(frame, i, j):
    if not j:
        return frame
    x, y, z = frame
    third = z if j < 3 else y
    if (32262998 >> (5*i+j)) & 1:
        third = times(-1, third)
    return dirs(frame)[j], x, third


def walk(points, v, frame, word):
    for i, j in zip(word, word[1:]):
        assert v in points and sub(v, frame[0]) not in points
        for s in ORDER[i].split(str(j))[0]:
            points -= {add(v, dirs(frame)[int(s)])}
        points -= {v}
        v = add(v, dirs(frame)[j])
        frame = advance(frame, i, j)
    assert v in points
    return points, v, frame


def sharp(n):
    x, y = add(Z, Y), sub(Z, Y)
    star = (X, Z, times(-1, Z), Y)
    spine = [add(x, times(j, Y)) for j in range(n+1)]
    graph = {O, y, *spine, *star}
    for j in range(0, n+1, 2):
        for e in (X, times(-1, X), Z, times(-1, Z)):
            if j or e != times(-1, Z):
                leaf = add(spine[j], e)
                assert leaf not in graph and graph & neighbors(leaf) == {spine[j]}
                graph.add(leaf)
    graph = frozenset(graph)
    assert graph & neighbors(y) == {Z}
    assert graph & neighbors(Y) == {x, O}
    assert graph & neighbors(Z) == {x, y, O}
    assert graph & neighbors(X) == graph & neighbors(times(-1, Z)) == {O}

    # Reconstruct the start frame for an incoming 4,3 turn and check all deletions.
    past = [add(sub(times(-1, X), Y), times(j, Z)) for j in range(17)]
    full = graph | frozenset(past) | {times(-1, X)}
    frames = [(times(-1, Z), a, b) for a, b in product(STEPS, repeat=2)]
    frame, = [f for f in frames if advance(advance(f, 0, 4), 4, 3) == FRAME]
    assert walk(full, past[-1], frame, [0]*17+[4, 3]) == (graph, O, FRAME)
    for j, t in ((3, 4), (1, 3)):
        h, v, _ = walk(graph, O, FRAME, [3, j, t])
        assert v == x and set(spine) <= h
        assert (Y in h) == (j == 3)

    # Independent counts by deletion, with a single marked vertex at the tip.
    tip = spine[-1]

    @cache
    def count(h):
        if not h:
            return 1
        v = min(h, key=lambda w: (w[1], w[0], w[2]))
        return count(h-{v}) + count(h-{v}-neighbors(v))

    def mean(h):
        return (-1)**norm(tip)*F(count(h-{tip}-neighbors(tip)), count(h))

    h = graph-{O}
    C = mean(h-set(star))-mean(h)
    assert C > 0
    flow = {}
    for u in star:
        flow[u] = (mean(h-{u})-mean(h))/C
        h -= {u}
    R = F(count(h-{x}-neighbors(x)), count(h-{x}))
    t = F(0)
    for j in range(n, -1, -1):
        leaves = 0 if j % 2 else (4 if j else 3)
        t = 1/(2**leaves*(1+t))
    assert R == t
    assert flow[X] == flow[times(-1, Z)] == 0
    assert flow[Z]+flow[Y] == 1
    assert flow[Z]/flow[Y] == (1+R)/(3+R)
    assert flow[Z] == (1+R)/(4+2*R)
    return flow[Z]


if __name__ == "__main__":
    constants()
    cases()
    vals = [sharp(n) for n in range(1, 34)]
    assert F("0.25769") < vals[-1] < F("0.25770")
    print("Remote sharpness construction PASS at 33 lengths")
