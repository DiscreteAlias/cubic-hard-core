"""Certify a positive solution of the exact moment and score equations.

No solver, numerical packages or precomputed mixture weights are needed.
An approximate inverse is only a proposal. Every acceptance test is exact.
"""
from fractions import Fraction as F
from pathlib import Path
from atoms import Region, arcs, ln, configure

if not __debug__:
    raise RuntimeError("assertions required")

ROOT = Path(__file__).resolve().parent
SCALE = 1 << 144


def fixed(x):
    return (x.numerator*SCALE)//x.denominator


def propose_inverse(a):
    n = len(a)
    z = [[x/SCALE for x in row]+[float(i == j) for j in range(n)]
         for i, row in enumerate(a)]
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(z[k][i]))
        z[p], z[i] = z[i], z[p]
        pivot = z[i][i]
        src = z[i] = [x/pivot for x in z[i]]
        for j in range(n):
            if i != j:
                f = z[j][i]
                if f:
                    z[j] = [x-f*y for x, y in zip(z[j], src)]
    return [[round(x*SCALE) for x in row[n:]] for row in z]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def norm(x):
    return sum(map(abs, x))


def solve(a):
    """Entries of the real matrix differ from a/SCALE by <=2/SCALE."""
    n = len(a)
    assert n and all(len(row) == n for row in a)
    inv = propose_inverse(a)
    cols = list(zip(*a))
    # Induced max norm of I - (inv/SCALE) A, numerator over SCALE**2.
    error = max(sum(abs(dot(row, col)-int(i == j)*SCALE**2)
                    for j, col in enumerate(cols)) + 2*n*norm(row)
                for i, row in enumerate(inv))
    assert 2*error < SCALE**2
    # Refine using only integers. Only the final residual matters.
    x = [row[0] for row in inv]
    def residual():
        return [int(i == 0)*SCALE**2-dot(row, x) for i, row in enumerate(a)]
    for _ in range(18):
        r = residual()
        x = [v+dot(row, r)//SCALE**2 for v, row in zip(x, inv)]
    delta = max(map(abs, residual())) + 2*norm(x)
    # ceil(2 ||inv||_infty * delta / SCALE**2), in units of 1/SCALE.
    radius = (2*max(map(norm, inv))*delta+SCALE**2-1)//SCALE**2
    assert min(x) > radius and radius*10**20 < SCALE
    print(f"Certified inverse defect < 1/2, weight radius < 10^-20, "
          f"minimum weight > {(min(x)-radius)*10**12//SCALE}/10^12")
    return x, radius


def system(rows, joint_test=False):
    keys = ['norm']+[('state', s) for s in range(1, len(arcs)-1)]
    keys += [(c, k) for c in ('P','D') for k in range(1, 32)]
    keys += [('step', s, i) for s in range(1, len(arcs)) for i in list(arcs[s])[:-1]]
    if joint_test:
        keys.append(('D4', 17))
    keys += ['logshift', 'Hshift', 'cubeshift', 'log2shift', 'Qshift', 'score']
    assert len(keys) == len(rows)
    for row in rows:
        assert sum(row.get(('state', s), 0) for s in range(1, len(arcs))) == 0
        for s in range(1, len(arcs)):
            assert sum(row.get(('step', s, i), 0) for i in arcs[s]) == row.get(('state', s), 0)
    print(f"{len(keys)} equations, {len(rows)} joint atoms")
    return [[fixed(row.get(k, 0)) for row in rows] for k in keys]


def interval(values, x, radius):
    column = [fixed(y) for y in values]
    mid = dot(column, x)
    err = 2*norm(x)+radius*(norm(column)+2*len(x))
    return F(mid-err, SCALE**2), F(mid+err, SCALE**2)


def checks(rows, x, radius, mode):
    tests = [
        ('p', F('.22978'), F('.2415')), ('logp', -ln(F('4.35198')) + F(1, 10**20), 0),
        ('five', F('.236'), F('.8')), ('squares', F('3.135'), F('7.18')),
        ('A', F('.0733'), 2), ('theta', F('.2028'), 1),
        ('B', F('.0744'), 20), ('gap', F('.00225'), 3), ('L', F('.00232'), 4)]
    for k, low, high in tests:
        l, h = interval([r[k] for r in rows], x, radius)
        assert low < l <= h < high
        scale = 10**7
        print(f"{k} in [{l*scale//1}, {-(-h*scale//1)}] / 10^7")
    if mode != 'atoms':
        for k, low in [('J', F('.0058')), ('low', F('.0004'))]:
            l, h = interval([r[k] for r in rows], x, radius)
            assert low < l <= h < 1
            print(f"{k} in [{l*scale//1}, {-(-h*scale//1)}] / 10^7")
    else:
        assert all(r['J'] == r['low'] == 0 for r in rows)
    for k, name in [('costR', 'low-degree'), ('costJ', 'square')]:
        l, h = interval([r[k] for r in rows], x, radius)
        print(f"{name} excess in [{l*scale//1}, {-(-h*scale//1)}] / 10^7")
        if mode in ('atoms', 'refit') or (mode == 'no-square' and k == 'costJ'):
            assert l > 0
        elif mode != 'tight' or k != 'costJ':
            assert h < 0
        if mode == 'tight' and k == 'costJ':
            assert F('.000644255') < l <= h < F('.000644256')


def add_costs(r):
    r['costR'] = -r['logp'] + r['low']*ln(F('.6')) - ln(F('4.23146'))
    r['costJ'] = -r['logp'] + r['J']*ln(F('.9')) - ln(F('4.25964'))


def verify(name, rule):
    configure(rule)
    print(f"{name}.txt, {len(arcs)-1} labels after the seed")
    with (ROOT/(name+'.txt')).open() as f:
        rows = [Region(list(map(int, line.split()))).evaluate() for line in f]
    for r in rows:
        add_costs(r)
    solution = solve(system(rows, name == 'fourth'))
    if name == 'fourth':
        l, h = interval([r.get(('P4', 2), 0) for r in rows], *solution)
        assert F('-0.007666314') < l <= h < F('-0.007666313')
        print(f"Four-child +Y ordinary residual in [{l*10**9//1}, {-(-h*10**9//1)}] / 10^9")
    checks(rows, *solution, name)
    print("Exact zero score, positive mixture, angular and signed transport PASS")
    return rows


def load_prices(name, divisor, tests):
    prices = {}
    for line in (ROOT/name).read_text().splitlines():
        *key, n = line.split()
        k = key[0] if len(key) == 1 else (key[0], int(key[1]))
        assert k not in prices
        prices[k] = F(int(n), divisor)
    assert set(prices) == set(tests)
    return prices


def separate(rows):
    # This smaller system uses no state names and hence allows complete pooling.
    tests = [(c, k) for c in ('P', 'D') for k in range(1, 32)]
    tests += [('D4', 17), 'score', 'logshift']
    prices = load_prices('prices.txt', 10**9, tests)
    assert len(rows) == 585
    total = 1+sum(map(abs, prices.values()))
    assert total < 4538
    # All log-containing entries have error below 2^-200. No inversion here.
    minimum = min(r['costJ']+sum(v*r.get(k, 0) for k, v in prices.items())
                  for r in rows)
    lower = minimum - total*F(1, 2**200)
    assert lower > F('.000644255')
    print(f"All {len(rows)} columns have priced excess > 0.000644255")
    print("Absolute sum of coefficients including cost < 4538")
    assert lower/total > F('.000000141')
    omissions = {'tight': None, 'no-square': None, 'no-ordinary': ('P',4),
                 'no-signed': ('D',1), 'no-degree-pair': ('D4',17),
                 'no-log-transport': 'logshift'}
    for line in (ROOT/'supports.txt').read_text().splitlines():
        label, *support = line.split()
        omit = omissions.pop(label)
        ids = list(map(int, support))
        assert ids == sorted(set(ids)) and min(ids)>=0 and max(ids)<len(rows)
        control = [rows[i] for i in ids]
        keys = ['norm']+[k for k in tests if k != omit]
        print(label, len(keys), "equations on", len(control), "columns")
        x, radius = solve([[fixed(r.get(k, 0)) for r in control] for k in keys])
        checks(control, x, radius, label)
        if omit is not None:
            l, h = interval([r.get(omit, 0) for r in control], x, radius)
            assert h < 0 or l > 0
            scale = 10**10
            print(f"omitted residual in [{l*scale//1}, {-(-h*scale//1)}] / 10^10")
    assert not omissions
    print("Pooled separation and five deletion controls PASS")
    ray(rows, tests)


def ray(rows, tests):
    # Same ordinary law for all coefficient values on this ray.
    configure({9: (0,1,1)})
    data = list(map(int, (ROOT/'third.txt').read_text().splitlines()[105].split()))
    from atoms import geometry
    assert data[0] == 9 and geometry(9)[2][4] == (0,1,-1)
    assert data[4+3*4] == 132 and Region(data).evaluate().items() <= rows[481].items()
    left, right, *support = (ROOT/'ray-support.txt').read_text().split()
    left, right = F(left), F(right)
    assert left == F('116.106883') and right == F('116.106884')

    def modified(parameter):
        data[4+3*4] = parameter
        r = Region(data).evaluate()
        add_costs(r)
        return r

    ids = list(map(int, support))
    assert ids == sorted(set(ids)) and min(ids)>=0 and max(ids)==585 and 481 not in ids
    augmented = rows + [modified(left)]
    control = [augmented[i] for i in ids]
    print(f"Single coefficient replacement {left}, {len(control)} columns")
    x, radius = solve([[fixed(r.get(k, 0)) for r in control] for k in ['norm']+tests])
    checks(control, x, radius, 'replacement')
    l, h = interval([r['costJ'] for r in control], x, radius)
    assert F('-0.000000000028') < l <= h < F('-0.000000000026')
    print("Replacement square excess strictly between -28 and -26 times 10^-12")

    prices = load_prices('ray-prices.txt', 10**14, tests)
    assert prices['score'] < 0
    def linear(r):
        return r['costJ'] + sum(v*r.get(k, 0) for k, v in prices.items() if k != 'score')

    base, end = modified(right), rows[481]
    margin = min(linear(r)+prices['score']*r['score'] for r in rows+[base])
    total = 1+sum(map(abs, prices.values()))
    assert margin - F(1,2**200)*total > F(5,10**12)
    # Increasing the parameter from 'right' to 132 moves the normalized D
    # through an affine segment. The rest of the ray continues that segment.
    slope = linear(end)-linear(base)
    for i in range(5):
        u = base.get(('exit', i), 0)
        v = end.get(('exit', i), 0)
        if u:
            slope -= prices['score']*(v-u)*ln(u)
        else:
            assert not v
    assert slope - F(4,2**200)*total > 0
    print("All original columns and the entire ray from 116.106884 have excess > 5/10^12")


if __name__ == '__main__':
    all_rows = verify('atoms', {})
    all_rows.extend(verify('refit', {17: (0,1,1)}))
    all_rows.extend(verify('third', {9: (0,1,1)}))
    separate(all_rows)
    fourth = verify('fourth', {9: (0,1,1)})
