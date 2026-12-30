"""Strict drift for every exit at fixed ordinary data, independent of step law."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from atoms import O, Region, add, arcs, configure, geometry, neg, norm, states, steps

if not __debug__:
    raise RuntimeError("assertions required")
root = Path(__file__).resolve().parent
cases = [('atoms', {}), ('refit', {17: (0,1,1)}),
         ('third', {9: (0,1,1)}), ('fourth', {9: (0,1,1)})]


def load():
    first, *table = (root/'drift.txt').read_text().splitlines()
    masks = list(map(int, first.split()))
    assert masks == [0,1,2,4,8,16,3,6,9,10,12,17,18,20,24]
    weights = {}
    for line in table:
        a, degree, *v = map(int, line.split())
        assert len(masks) == len(v) and (a,degree) not in weights
        assert abs(v[0]) <= 225992 and sum(map(abs, v[1:])) <= 1477428
        weights[a,degree] = dict(zip(masks,v))
    assert set(weights) == {(a,d) for a in range(5) for d in (3,4,5)}
    return weights


def potential(region, coeff, neighbors, vac):
    # Conditional probabilities by integer counting. Unavailable bits are zero.
    den = region.count(vac)[0]
    num = coeff[0]*den
    for mask, c in coeff.items():
        if not mask or not c:
            continue
        indices = [j for j in range(5) if (mask>>j)&1]
        if any(j not in neighbors for j in indices):
            continue
        occupied = {neighbors[j] for j in indices}
        # Every subquery in the inclusion-exclusion expansion reduces to
        # independent vacancies of size <= 5 by adjacent-site elimination.
        for six in combinations(vac | occupied, 6):
            assert any(norm(add(x,neg(y))) == 1 for x,y in combinations(six,2))
        count = region.count(vac, occupied)[0]
        assert 0 <= 2*count <= den
        num += c*count
    assert abs(num) <= 965000*den
    return F(num, den)


def physical_control(weights):
    # Full two-ball entered from -X. Ignore the inaccessible site -2X.
    configure({})
    row = arcs[1]
    assert tuple(row) == (0,4,2,3,1)
    n = len(geometry(1)[2])
    assert n == 17
    r = Region([1,128]+[256,256,1]*n)
    assert r.p == F(131072,285171)
    start = potential(r, weights[0,5], {i: steps[i] for i in row}, set())
    child = potential(r, weights[2,5], r.second[2], {O, steps[0], steps[4]})
    assert start-child == F(-228310119837131,855608057)
    print(f"Full two-ball control, symbol 2 drift = {start-child}")


def main():
    weights = load()
    total = 0
    least = None
    for name, rule in cases:
        configure(rule)
        n, edges = 0, 0
        for line in (root/(name+'.txt')).read_text().splitlines():
            region = Region(list(map(int, line.split())))
            s = region.s
            row = arcs[s]
            here = potential(region, weights[states[s][0],len(row)],
                             {i: steps[i] for i in row}, set())
            vac = {O}
            for i, j in row.items():
                assert states[j][0] == i
                after = potential(region, weights[i,len(arcs[j])], region.second[i], vac)
                gap = here-after
                assert gap > 998
                least = gap if least is None else min(least, gap)
                vac.add(steps[i])
                edges += 1
            n += 1
        print(f"{name} ordinary laws={n}, exits={edges}")
        total += edges
    print(f"All {total} transitions PASS, minimum drift > {least*10**5//1}/10^5")
    assert F(998,2954856) > F('.0003377')
    assert (998-2954856*F('.00016'))*3675 > 1930000
    print("Mean distance and finite segment bounds PASS")
    physical_control(weights)


if __name__ == '__main__':
    main()
