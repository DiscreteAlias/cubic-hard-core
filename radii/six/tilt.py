"""Local incidence inequality and profile-specific tilt coefficients."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import prod

from verify import C, F, N, S, T, b, p4, shape

# For two or more deleted neighbors use the improved multiplier in column r.
# For one neighbor we use the original, pair-specific value.
MULT = {300: (0, 298, 734, 1788, 3611, 6488),
        210: (0, 548, 1216, 3040, 5916),
        111: (0, 879, 2265, 5142)}
SHAPES = (300, 210, 111)
GRID = 64
DEN = 10**10
TARGET = 2900


def exp_bound(x):
    assert 0 <= x <= 4
    term = total = Q(1)
    for i in range(1, 21):
        term *= x/i
        total += term
    return total+term*x/(21-x)


def ceiling(a, b):
    return (a+b-1)//b


@cache
def integral(kind, load):
    """Lower bounds on integral (1-U^s)/s at scale DEN, s=1,2,3."""
    u = C["v", kind]
    a, b0 = u.numerator, u.denominator-u.numerator
    assert 0 <= load <= 40000
    sums = [0]*4
    for t in range(1, GRID+1):
        x, y = load*t, 10000*GRID
        # Upper exponential series with each term rounded up, then a
        # geometric upper bound for the entire tail starting at power 21.
        term = exp = DEN
        for i in range(1, 21):
            term = ceiling(term*x, y*i)
            exp += term
        exp += ceiling(term*x, 21*y-x)
        num, den = a*exp, b0*DEN+a*exp
        for s in (1, 2, 3):
            sums[s] += (den**s-num**s)*DEN//(s*den**s)
    return tuple(x//GRID for x in sums)


def conditional(j, t):
    d, m = len(N[j]), len(F[j]-t)
    return Q((1 << d)+1, (1 << (d+m))+1)


@cache
def check_stars():
    maxima = {}
    for j in S[3]:
        h = shape(j)
        d = len(N[j])
        row = []
        for r, z in enumerate(MULT[h]):
            price = max(sum(b(j, k) for k in group)
                        for group in combinations(N[j], r))
            assert Q(z, 10000) >= price
            if r == 1:
                assert Q(z, 10000) == price
            if r >= 2:
                assert exp_bound(Q(z, 10000)) <= (1+Q(1, 2**(d-r)))/(1+C["j", h])
            row.append(int(price*10000))
        assert len(row) == d+1 and maxima.setdefault(h, row) == row

    # A profile of incident types, intersection sizes and conditional
    # probabilities depends only on the position of T around v.
    stars = set()
    for v in S[2]:
        for t in T:
            if v not in t:
                continue
            row = tuple(sorted((shape(j), len(t & F[j]), conditional(j, t))
                               for j in N[v]))
            stars.add((shape(v), row))
    for kind, row in sorted(stars):
        alpha = integral(kind, TARGET)
        options = [range(len(MULT[h])) for h, _, _ in row]
        for rs in product(*options):
            load = sum(MULT[h][r] for (h, _, _), r in zip(row, rs))
            assert load <= 40000
            if load <= TARGET:
                continue
            actual = integral(kind, load)
            # A single-deletion value might be smaller than the maximum
            # used in load. This only helps the stated comparison.
            assert sum(w*(MULT[h][r]*actual[s]-maxima[h][r]*alpha[s])
                       for (h, s, w), r in zip(row, rs)) >= 0


def strengthened(records, profiles):
    """Yield the three lower bounds (scaled by 10^9) for each profile."""
    check_stars()
    assert len(records) == 64*38
    groups = {h: [i for i, j in enumerate(S[3]) if shape(j) == h] for h in SHAPES}
    g = {}
    for a in range(64):
        for i in range(38):
            g[a, i] = Q(65*records[a, i], 64*C["W", a])
            assert 0 < g[a, i] <= 1
    # All placements of a pair (j,v) of given shapes are equivalent.
    units = {}
    selected = {}
    for kind in SHAPES:
        i = groups[kind][0]
        j = S[3][i]
        for v in sorted(F[j]):
            key = (kind, shape(v))
            if key in units:
                continue
            coeff = integral(shape(v), TARGET)
            units[key] = [C["W", a]/C["W", 0]*conditional(j, t)
                          * Q(coeff[len(t & F[j])], DEN) if v in t else Q(0)
                          for a, t in enumerate(T)]
            selected[key] = i

    scale = 10**13
    rounded = [[int(g[a, i]*scale) for a in range(64)] for i in range(38)]
    for m in profiles:
        result = {}
        for key, w in units.items():
            i = selected[key]
            eligible = [[j for j in groups[h] if j != i] for h in SHAPES]
            sums, mass = [], []
            for a in range(64):
                small = [z for E, n in zip(eligible, m)
                         for z in sorted(rounded[j][a] for j in E)[:n]]
                sums.append(sum(small))
                mass.append(int(w[a]*prod(small)*scale//(scale**len(small))))
            # For the real sorted selection x and the componentwise
            # smallest selection y, prod(x) >= prod(y)(1+sum(x-y)).
            # If every site of a shape has been deleted its charge is unused.
            numerator = sum(mass)*scale-sum(x*y for x, y in zip(mass, sums))
            for E, n in zip(eligible, m):
                prices = sorted(sum(x*y for x, y in zip(mass, rounded[j])) for j in E)
                numerator += sum(prices[:n])
            assert numerator >= sum(mass)*scale
            result[key] = Q(numerator, scale**2)
        yield [int(10**9*p4*Q(397, 1000)*
                   sum(result[h, shape(v)] for v in F[S[3][groups[h][0]]]))
               for h in SHAPES]
