"""Rational implications and independent enumeration on every rooted cube mask."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import factorial, prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def implications():
    cap = [F(k, 10**7) for k in (0, 1715730, 2117852, 2299808, 2403682, 2470880)]
    for d in range(1, 6):
        assert ((d-cap[d])/(d+1))**(d+1) <= cap[d] <= cap[5]
    assert F(87987, 100000)**200 < F(24, 25)**627
    assert F(83867, 100000)**2500 < F(42, 100)**507
    # 2 log(11/10) = 4 atanh(1/21).
    slope = F('0.19062')
    assert 4*sum(F(1, k*21**k) for k in (1, 3, 5)) > slope
    a, q = F('4.355'), F('1.33032')
    exp_lower = sum((slope*a)**k/factorial(k) for k in range(12))
    for d in (0, 5):
        linear = 1+slope*(d-a)
        assert linear > 0
        assert exp_lower*linear/q**2 - cap[5]*d > 3*F('0.0733')
    assert F('0.0733')*F(67, 66) > F('0.0744')
    assert F('0.0744')/32 > F('0.00232')
    assert F('0.0744')/33 > F('0.00225')
    print("degree caps, two frequency cutoffs, affine minorant and occupation bounds PASS")


# The three coordinate bits index the eight sites. Root is site 0.
def adjacent(i, j):
    return (i ^ j).bit_count() == 1


def sites(mask):
    return tuple(i for i in range(8) if mask >> i & 1)


@lru_cache(None)
def samples(g):
    return tuple(s for s in range(256) if not s & ~g
                 and not any(adjacent(i, j) for i in sites(s) for j in sites(s)))


@lru_cache(None)
def p(g, i):
    return F(sum(s >> i & 1 for s in samples(g)), len(samples(g)))


@lru_cache(None)
def field(s):
    return sum((-1)**i.bit_count() for i in sites(s))


@lru_cache(None)
def mean(g):
    return F(sum(map(field, samples(g))), len(samples(g)))


@lru_cache(None)
def response(g, i):
    vacant = g ^ (1 << i)
    occupied = tuple(s for s in samples(g) if s >> i & 1)
    return (-1)**i.bit_count()*(F(sum(map(field, occupied)), len(occupied))-mean(vacant))


def cube():
    orders = swaps = atoms = 0
    for g in range(1, 256, 2):
        c = response(g, 0)
        n = tuple(j for j in sites(g) if adjacent(j, 0))
        cavity = g ^ 1
        for order in permutations(n):
            h = cavity
            flow = 0
            for k, i in enumerate(order):
                pi = p(h, i)
                ci = response(h, i)
                delta = (mean(h ^ (1 << i))-mean(h))/c
                assert delta == pi*ci/c > 0
                flow += delta
                # Conditional score after vacancy of the root and earlier siblings.
                for s in samples(h):
                    lhs = pi*((field(s)-mean(g))/c - (mean(h)-mean(g))/c)
                    rhs = -delta * (-(field(s)-mean(h))/ci)
                    assert lhs == rhs
                    atoms += 1
                for j in order[k+1:]:
                    x = i ^ j
                    ratio = p(h, j)/p(h ^ (1 << i), j)
                    assert ratio >= 1
                    if h >> x & 1:
                        child = h ^ (1 << i)
                        for seq in permutations([y for y in sites(child) if adjacent(y, i)]):
                            sub = child
                            for y in seq:
                                if y == x:
                                    break
                                sub ^= 1 << y
                            pix = p(sub, x)
                            assert ratio >= 1+pi*pix/(1-pix)
                            swaps += 1
                h ^= 1 << i
            assert flow == 1-1/c
            assert F(len(samples(h)), len(samples(cavity))) == p(g, 0)/(1-p(g, 0))
            orders += 1

    g = 0b1111   # a single square
    cavity = g ^ 1
    assert p(cavity, 1) == p(cavity, 2) == F(2, 5)
    assert p(cavity ^ 2, 3) == p(cavity ^ 2, 2) == F(1, 3)
    assert p(cavity, 2)/p(cavity ^ 2, 2) == 1 + F(2, 5)*F(1, 2)
    ratio = p(g, 0)/(1-p(g, 0))/prod(1-p(cavity, j) for j in (1, 2))
    assert ratio == F(10, 9)
    print(f"128 rooted cube masks, {orders} orders, {swaps} square comparisons, "
          f"{atoms} conditional score checks and sharp four-cycle PASS")


if __name__ == '__main__':
    implications()
    cube()
