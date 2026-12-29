"""Early-route observables from radius-two vacancy probabilities and signed masses."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertions")

X, Y, Z = axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
O = (0, 0, 0)
orders = ("05342", "03542", "30542", "04352", "04532")


def neg(x):
    return tuple(-a for a in x)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def move(f, d):
    return neg(f[d//2]) if d % 2 else f[d//2]


def child(f, last, d):
    if d == 0:
        return f, 0
    a = d-1
    z = f[3-d//2]
    if (32262998 >> (5*last+a)) & 1:
        z = neg(z)
    return (move(f, d), f[0], z), a


def queries(f, last, present):
    """Current vertex is O. The back vertex has been deleted."""
    order = [int(d) for d in orders[last] if move(f, int(d)) in present]
    before = {O}
    for k, d in enumerate(order):
        i = move(f, d)
        g, a = child(f, last, d)
        later = {move(f, e) for e in order[k+1:] if e//2 != d//2}
        prefix = before | {i}
        for r in orders[a]:
            direction = move(g, int(r))
            x = add(i, direction)
            if x not in present:
                continue
            if direction in later:
                yield frozenset(before), i, frozenset(prefix), x
            prefix.add(x)
        before.add(i)


def adjacent(u, v):
    return sum(abs(a-b) for a, b in zip(u, v)) == 1


@lru_cache(maxsize=8192)
def reduce_vacant(B, i):
    """Express a vacancy mass as a linear combination on independent sets of size <= 5.
    Same function for P and D. The activity source must vanish at i.
    """
    for x, y in combinations(sorted(B), 2):
        if adjacent(x, y):
            z = Counter(reduce_vacant(B-{x}, i))
            z.update(reduce_vacant(B-{y}, i))
            z.subtract(reduce_vacant(B-{x, y}, i))
            return {K: v for K, v in z.items() if v}
    if len(B) > 5:
        assert len(B) == 6 and all(adjacent(x, i) for x in B)
        return {frozenset(): 2, frozenset({i}): -2}
    return {B: 1}


def observables(f, last, present, vacancy, signed):
    """Use exact vacancy masses on independent sets of size <= 5.
    Returns A, the early flow, and its signed coefficients for fixed P.
    """
    A = 0
    coefficients = Counter()
    for earlier, i, before, x in queries(f, last, present):
        def probability(B):
            return sum(z*vacancy(K) for K, z in reduce_vacant(B, i).items())
        p = 1 - probability(earlier | {i})/probability(earlier)
        end = before | {x}
        A += p*(1 - probability(end)/probability(before))
        for B, sign in ((before, 1), (end, -1)):
            factor = sign*p/probability(B)
            for K, z in reduce_vacant(B, i).items():
                coefficients[K] += factor*z
    coefficients = {K: z for K, z in coefficients.items() if z}
    theta = sum(z*signed(B) for B, z in coefficients.items())
    return A, theta, coefficients


def positions(f, last):
    present = {O}
    for d in (0, 2, 3, 4, 5):
        u = move(f, d)
        present.add(u)
        for e in range(6):
            present.add(add(u, move(f, e)))
    if last == 1:  # last exit at the predecessor, so its other neighbors are gone
        present -= {add(neg(f[0]), move(f, d)) for d in range(1, 6)}
    return present


def geometry():
    count = Counter()
    frames = exceptions = subsets = 0
    for perm in permutations(axes):
        for rev in product((False, True), repeat=3):
            f = tuple(neg(x) if r else x for x, r in zip(perm, rev))
            frames += 1
            for last in range(5):
                mask = positions(f, last)
                paths = list(queries(f, last, mask))
                assert len(paths) == 8
                for earlier, i, before, x in paths:
                    assert earlier | {i} <= before and x not in before
                    assert add(x, neg(i)) in mask
                    assert max(sum(map(abs, y)) for y in before | {x}) == 2
                    assert len(before) <= 7
                    count[len(before)] += 1
                    # Holes can only remove pins. Check *all* possible subsets.
                    B = before | {x}
                    for k in range(6, len(B)+1):
                        for K in combinations(B, k):
                            subsets += 1
                            if not any(adjacent(v, u) for v, u in combinations(K, 2)):
                                assert k == 6 and all(adjacent(v, i) for v in K)
                                exceptions += 1
                    for pins in (earlier, earlier | {i}, before, B):
                        assert max(map(len, reduce_vacant(pins, i))) <= 5
    assert frames == 48 and sum(count.values()) == 48*40 and count[7]
    assert exceptions == 48*6
    print(f"{subsets} subsets with at least six sites, {exceptions} independent, all full neighborhoods PASS")
    print("48 signed frames, 5 incoming symbols, 8 transverse pairs, "
          f"bounds by number of prior vacancies {dict(sorted(count.items()))}")


def example():
    # Enter the predecessor -X from -X-Y, taking it first at the graph root.
    # In its frame (+Y,-X,+/-Z) the next step is symbol 2, in direction +X.
    old = (Y, neg(X), Z)
    f, last = child(old, 0, 3)
    assert f[:2] == (X, Y) and last == 2 and move(old, 3) == X
    target = add(X, Y)
    mask = {O, neg(Y), X, Y, add(X, X), add(X, neg(Y)), add(X, Z), add(X, neg(Z)), target}
    parent = neg(X)
    start = add(parent, neg(Y))
    after = (mask | {parent, start}) - {start, parent}
    for d in orders[0]:
        if d == '3':
            break
        after.discard(add(parent, move(old, int(d))))
    assert after == mask
    path = next(t for t in queries(f, last, mask) if t[1] == X and t[3] == target)
    assert len(path[2]) == 7

    # Perturb only shell two, so local flip equations at v and i have zero source.
    # Enumerate every independent set in this rooted region.
    vertices = sorted(mask)
    states = []
    for bits in product((0, 1), repeat=len(mask)):
        s = {v for v, bit in zip(vertices, bits) if bit}
        if all(sum(abs(a-b) for a, b in zip(v, u)) != 1 for v in s for u in s):
            states.append((s, sum(sum(map(abs, x)) == 2 for x in s)))

    def mean(data):
        return F(sum(y for s, y in data), len(data))

    def response(data, u):
        return mean([(s, y) for s, y in data if u in s])-mean([(s, y) for s, y in data if u not in s])

    def vacant(B):
        return [(s, y) for s, y in states if not s & B]

    def prob(B):
        return F(len(vacant(B)), len(states))

    c = response(states, O)

    def signed(B):
        return prob(B)*(mean(vacant(B))-mean(states))/c

    A, theta, coef = observables(f, last, mask, prob, signed)
    assert max(map(len, coef)) <= 5
    for B in coef:
        assert not any(adjacent(v, u) for v, u in combinations(B, 2))
    total = mass = F(0)
    for earlier, i, before, x in queries(f, last, mask):
        for pins in (earlier, earlier | {i}, before, before | {x}):
            for measure in (prob, signed):
                assert measure(pins) == sum(z*measure(K) for K, z in reduce_vacant(pins, i).items())
        first, second = vacant(earlier), vacant(before)
        pi = F(sum(i in s for s, _ in first), len(first))
        px = F(sum(x in s for s, _ in second), len(second))
        ci, cx = -response(first, i), response(second, x)
        assert min(ci, cx) > 0
        total += pi*px
        mass += (pi*ci/c)*(px*cx/ci)
    assert (total, mass) == (A, theta)
    print(f"Attained seven prior vacancies, finite example A={A} two-step flow={theta} PASS")


if __name__ == '__main__':
    geometry()
    example()
