"""Exact core counts, a sharp continuation bound, and the one-gate tilt."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys
from grid import exp_bounds, series

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "feasibility"))
from ordinary import O, Region, add, arcs, configure, geometry, load, neg, norm, steps

if not __debug__:
    raise RuntimeError("assertions required")

A, B = 131072, 285171
configure({})
shell = geometry(1)[2]
assert len(shell) == 17 and tuple(arcs[1]) == (0, 4, 2, 3, 1)
core = Region([1, 128]+[256, 256, 1]*len(shell))
prices = load()
empty = frozenset()


def count(vac=empty, occupied=empty):
    if vac & occupied:
        return 0
    # With all fields 1/2 the core has 2^17 center-occupied configurations.
    n, r = divmod(A*core.count(vac, occupied)[0], core.count(empty, {O})[0])
    assert not r
    return n


assert count() == B
faces = []
for z in product(range(-3, 4), repeat=3):
    if norm(z) == 3:
        f = frozenset(x for x in shell if norm(add(x, neg(z))) == 1)
        if f:
            faces.append(f)
assert len(faces) == len(set(faces)) == 37


def check_peak():
    # Missing visible shell-two vertex, or at least two exterior sites.
    assert min(count({x}) for x in shell) == 145153
    assert F(A//2, 145153) < F('0.452')
    tau = F('0.4594')
    def residual(f):
        assert count(f, {O}) == A >> len(f)
        return count(f, {O}) - tau*count(f)
    for f, g in combinations(faces, 2):
        assert max(residual(f), residual(g), residual(f | g)) < 0
        assert 32*residual(empty) + residual(f)+residual(g) < 0
    # Unbounded exterior. m is the small root of 16m^2-33m+1.
    lo, hi = F('.030761837901117'), F('.030761837901118')
    assert 16*lo**2-33*lo+1 > 0 > 16*hi**2-33*hi+1
    def value(f, q):
        return (A*(1-q) + count(f, {O})*q)/(B*(1-q) + count(f)*q)
    target = frozenset({(0, -2, 0)})
    assert target in faces and count(target) == 145153
    for f in faces:
        assert B*count(f, {O}) < A*count(f)
        if count(f) != 145153:
            assert value(f, lo) < F('.459493')
    assert F('.459496728501916') < value(target, hi)
    assert value(target, lo) < F('.459496728501917')
    print('Sharp continuation bound and two-gate cutoff PASS')


def row(vac, nb, l, face):
    # The denominator and the numerator of V are affine in the exterior odds r.
    def data(f):
        n = 0
        for mask, c in prices[l, 5].items():
            taken = {x for i, x in nb.items() if mask >> i & 1}
            n += c*count(vac | f, taken)
        return count(vac | f), n
    (d, a), (e, b) = data(empty), data(face)
    assert d > 0 and e > 0 and len(nb) == 5
    return d, e, a, b


def potential(line, r):
    d, e, a, b = line
    return F(a+b*r, d+e*r)


def rows(face):
    source = row(empty, dict(enumerate(steps)), 0, face)
    vac = {O}
    dest = []
    for i in arcs[1]:
        dest.append(row(vac, core.second[i], i, face))
        vac.add(steps[i])
    dest.append((count(vac), count(vac | face), 0, 0))
    return source, dest


# Upward exponential lookup. exp(1/1000) < 1.001000501.
assert exp_bounds(F(1, 1000))[1] < F('1.001000501')
exp_scale = 10**9
exp_up = [exp_scale]
for _ in range(4000):
    exp_up.append((exp_up[-1]*1001000501 + exp_scale-1)//exp_scale)


def check_tilt():
    partitions = 512
    divisor = 94000
    # log(1/r) times 2.85, or the cap .66 per available exterior neighbor.
    outer = []
    for j in range(partitions):
        r = F(j, partitions)
        if r < F(1, 4):
            outer.append(F('3.30'))
        else:
            z = (1-r)/(1+r)
            assert 0 <= z <= F(3, 5)
            outer.append(F('2.85')*(series(z) + 4*z**33))

    maximum = [F(0)]*4
    unweighted = [F(0)]*4
    for f in faces:
        m = len(f)
        src, children = rows(f)
        assert src[:2] == (B, count(f))
        # Every root t belongs to [.596,.616] since p decreases in r.
        assert F(B+src[1], B+src[1]-A-(A >> m)) > exp_bounds(F('.596'))[1]
        assert F(B, B-A) < exp_bounds(F('.616'))[0]
        if f == {(0, -2, 0)}:
            assert potential(src, 0)-potential(children[2], 0) == F(-228310119837131,855608057)
            # A single interval containing the extremizer's exterior odds.
            assert max(potential(src, r) for r in (0, F(1, 30))) - min(
                potential(children[2], r) for r in (0, F(1, 30))) < -266000
        for j in range(partitions):
            lo, hi = F(j, partitions), F(j+1, partitions)
            p = F(A+(A >> m)*lo, B+src[1]*lo)
            v = min(potential(src, lo), potential(src, hi))
            weighted = total = 0
            for child, after in zip(children, children[1:]):
                d, e = child[:2]
                g, h = after[:2]
                assert e*g >= h*d
                mass = p*hi*(e*g-h*d)/((d+e*lo)*(g+h*lo))
                gain = max(0, 998-v+max(potential(child, lo), potential(child, hi)))
                index = -((-1000*gain)//divisor)
                assert 0 <= index <= 4000
                weighted += mass*exp_up[index]/exp_scale
                total += mass
            factor = min(outer[j], F('0.66')*(6-m))/F('0.20')
            maximum[m] = max(maximum[m], factor*weighted)
            unweighted[m] = max(unweighted[m], factor*total)
    ceil = lambda x: -((-10000*x)//1)
    print('Tilted ratios, upper numerators over 10000', *map(ceil, maximum[1:]))
    print('Untilted ratios, upper numerators over 10000', *map(ceil, unweighted[1:]))
    assert max(maximum) < 1
    assert max(unweighted) < F('0.08')
    assert F('1.01')**250 < F('12.5')
    print('All 37 one-gate geometries PASS')


if __name__ == "__main__":
    check_peak()
    check_tilt()
