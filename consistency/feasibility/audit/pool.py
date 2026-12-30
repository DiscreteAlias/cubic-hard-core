"""Independent check of the 585-column separation and its one-parameter boundary."""
from decimal import Decimal, getcontext
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import prod
from pathlib import Path

BASE = Path('consistency/feasibility')
O = (0, 0, 0)
X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
D = (X, Y, (0, -1, 0), Z, (0, 0, -1))
ORDER = [(0, 4, 2, 3, 1), (0, 2, 4, 3, 1), (2, 0, 4, 3, 1),
         (0, 3, 2, 4, 1), (0, 3, 4, 2, 1)]
BALL = [v for v in product(range(-2, 3), repeat=3) if sum(map(abs, v)) <= 2]


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


@lru_cache(None)
def chart(prev, i):
    """Map child offsets to parent coordinates."""
    m = (X, Y, Z)
    if i:
        sign = -1 if 32262998 & (1 << (5*prev+i)) else 1
        m = (D[i], X, tuple(sign*z for z in (Z if i <= 2 else Y)))
    return {v: plus(D[i], tuple(sum(a*b for a, b in zip(v, row))
                               for row in zip(*m))) for v in BALL}


def geometry(trigger=None):
    # Retain the base holes separately, even if both rules predict the same window.
    states = [(0, frozenset([(-1, 0, 0)]), frozenset())]
    for prev, holes, extra in states:
        absent = set(holes) | {O}
        for i in ORDER[prev]:
            if D[i] not in absent | extra:
                rel = chart(prev, i)
                gone = frozenset(v for v in BALL if rel[v] in absent)
                inherited = frozenset(v for v in BALL if rel[v] in extra)
                if trigger and labels.index((i, gone)) == trigger:
                    inherited |= {(0, 1, 1)}
                state = (i, gone, inherited-gone)
                if state not in states:
                    states.append(state)
            absent.add(D[i])
    return [(prev, h | e) for prev, h, e in states]


labels = geometry()


def window(label):
    prev, holes = label
    exits = [i for i in ORDER[prev] if D[i] not in holes]
    children = {i: {k: chart(prev, i)[D[k]] for k in range(5)
                    if chart(prev, i)[D[k]] not in holes} for i in exits}
    outer = sorted({x for row in children.values() for x in row.values()})
    return exits, children, outer


# Closed intervals in units of 10^-88. Use exact integers for all four operations.
U = 10**88
getcontext().prec = 100


class I:
    def __init__(self, x, hi=None):
        if hi is not None:
            self.lo, self.hi = x, hi
        elif isinstance(x, I):
            self.lo, self.hi = x.lo, x.hi
        else:
            n, d = x.numerator * U, x.denominator
            self.lo, self.hi = n // d, -(-n // d)

    def __add__(self, other):
        y = I(other)
        return I(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        y = I(other)
        p = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return I(min(p)//U, -(-max(p)//U))

    __rmul__ = __mul__

    def __truediv__(self, y):
        assert y.lo > 0 or y.hi < 0
        return self * I(U*U // y.hi, -(-U*U // y.lo))


@lru_cache(32)
def ln(q):
    def log_int(n):
        assert n > 0
        if n == 1:
            return I(0)
        v = Decimal(n).ln()  # correctly rounded to nearest
        return I(I(Q(v.next_minus())).lo, I(Q(v.next_plus())).hi)
    return log_int(q.numerator) - log_int(q.denominator)


def subsets(items):
    return [set(c) for t in range(len(items)+1) for c in combinations(items, t)]


def mask(items):
    return sum(1 << i for i in items)


def column(label, m, data, ray=None):
    exits, child, outer = window(label)
    assert 0 < m < 256 and len(data) == 3*len(outer)
    r = dict(zip(outer, data[2::3]))
    scale = 1
    if ray is not None:
        assert r[0, 1, -1] == 132
        scale = ray.denominator
        r = {x: y*scale for x, y in r.items()}
        r[0, 1, -1] = ray.numerator
    assert all(1 <= value <= 255 for value in data[2::3])
    assert all(32 <= a <= b <= 256 for a, b in zip(data[::3], data[1::3]))

    # One term per latent bit and occupied first shell, with v fixed vacant.
    # g is scaled by 'scale'.  No tilt is included in the ordinary mass.
    terms = []
    for bit, prior in enumerate([256-m, m]):
        n = dict(zip(outer, data[bit::3]))
        for occupied in subsets(exits):
            blocked = {x for i in occupied for x in child[i].values()}
            w = prior*prod(512-n[x] if x in blocked else 512 for x in outer)
            mean = sum(n[x]*r[x] for x in outer if x not in blocked)
            terms.append((occupied, blocked, w, mean, n))

    def mass(rows, forced=frozenset()):
        z = t = 0
        for _, blocked, w, mean, n in rows:
            if forced.isdisjoint(blocked):
                # Each forced site replaces one free factor 512 by n[x].
                w = w // 512**len(forced) * prod(n[x] for x in forced)
                z += w
                t += w*(mean + sum((512-n[x])*r[x] for x in forced))
        return z, t

    # The v-occupied contribution equals the empty first-shell term.
    z0, t0 = mass(terms)
    z1, t1 = mass(row for row in terms if not row[0])
    C = Q(t1, z1) - Q(t0, z0)
    assert C > 0
    p = Q(z1, z0+z1)
    assert Q(1, 33) <= p <= Q(1, 2)

    def mark(num, den):
        z, t = num
        w, s = den
        return Q(z, w), Q(t*w-z*s, w*w)/C

    assert mark((z1, t1), (z0+z1, t0+t1))[1] == p*(1-p)
    P, R = [Q(0)]*32, [Q(0)]*32
    for S in subsets(exits)[1:]:
        P[mask(S)], R[mask(S)] = mark(mass(row for row in terms if S <= row[0]),
                                      (z0+z1, t0+t1))
    pair = R[17]*(len(exits) == 4)
    steps, logp = {}, ln(p)
    logshift, score = logp, logp
    ell, theta, A, gap, B = 0, Q(0), Q(0), Q(0), I(0)
    L = ln(Q(z1, z0))
    rows = terms
    for j, i in enumerate(exits):
        b = Q(mass(row for row in terms if i in row[0])[0], z0)
        den = mass(rows)
        pi, dpi = mark(mass(row for row in rows if i in row[0]), den)
        a = steps[i] = -dpi/(1-pi)
        assert 0 < a < 1 and Q(1, 33) <= pi <= b <= Q(1, 2)
        logshift -= a*ln(pi)
        score -= a*ln(a)
        gap += b-pi
        B += ln(b/pi)
        L -= ln(1-b)
        # The child star in parent orientation, conditioned only on E_i.
        moments = {0: (Q(1), Q(0))}
        for T in subsets(child[i])[1:]:
            u, v = mark(mass(rows, {child[i][k] for k in T}), den)
            moments[mask(T)] = u, v
            P[mask(T)] -= a*u
            R[mask(T)] += pi*v
            if len(child[i]) == 4 and mask(T) == 17:
                pair += pi*v
        rows = [row for row in rows if i not in row[0]]
        # Inclusion-exclusion of earlier child exits. Subtract the i-occupied
        # case only in the denominator, since it forces every child exit empty.
        before = []
        routes = Q(0)
        for k in ORDER[i]:
            if k not in child[i]:
                continue
            h, dh, t, dt = -pi, -dpi, Q(0), Q(0)
            for S in subsets(before):
                sign = (-1)**len(S)
                u, v = moments[mask(S)]
                h += sign*u
                dh += sign*v
                u, v = moments[mask(S | {k})]
                t += sign*u
                dt += sign*v
            pik = t/h
            flow = pi*(dt*h-t*dh)/(h*(h-t))
            assert flow > 0 and Q(1, 33) <= pik <= Q(1, 2)
            routes += flow
            if any(child[i][k] == plus(D[i], D[l]) for l in exits[j+1:]):
                ell += 1
                A += pi*pik
                theta += flow
            before.append(k)
        assert routes == a
    assert sum(steps.values()) == 1
    J = int(ell < 5+3*(len(exits)==5))
    low = int(len(exits) <= 3)
    excess = -logp + J*ln(Q('0.90')) - ln(Q('4.25964'))
    five = int(len(exits) == 5)
    # Signs are chosen so that every retained scalar slack must be positive.
    checks = [ell-Q('3.135'), theta-Q('.2028'), A-Q('.0733'), B-Q('.0744'),
              gap-Q('.00225'), L-Q('.00232'), J-Q('.0058'), low-Q('.0004'),
              Q('7.18')-ell, p-Q('.22978'), logp+ln(Q('4.35198')),
              logp-low*ln(Q('.60'))+ln(Q('4.23146')),
              Q('.2415')-p, -logp, five-Q('.236'), Q('.8')-five, 2-A,
              1-theta, -B+20, 3-gap, -L+4, 1-J, 1-low]
    u = [I(x) for x in P[1:] + R[1:] + [pair, score, logshift]]
    return u, excess, [I(x) for x in checks], steps, C/scale


def solve(matrix):
    """Outward-rounded Gaussian elimination on [A|b]."""
    n = len(matrix)
    for k in range(n):
        j = max(range(k, n), key=lambda i: abs(matrix[i][k].lo + matrix[i][k].hi))
        matrix[j], matrix[k] = matrix[k], matrix[j]
        row = matrix[k]
        assert row[k].hi < 0 or row[k].lo > 0
        for i in range(k+1, n):
            other = matrix[i]
            mul = other[k] / row[k]
            for j in range(k+1, n+1):
                other[j] = other[j] - mul*row[j]
    x = [None]*n
    for k in reversed(range(n)):
        row = matrix[k]
        x[k] = (row[n] - sum(row[j]*x[j] for j in range(k+1, n))) / row[k]
    return x


NAMES = [f'{m} {i}' for m in ('P', 'D') for i in range(1, 32)] + ['D4 17', 'score', 'logshift']
OMIT = {'no-ordinary': 'P 4', 'no-signed': 'D 1',
        'no-degree-pair': 'D4 17', 'no-log-transport': 'logshift', 'no-score': 'score'}

# New support with just the score row deleted. All weights are recomputed.
NO_SCORE = [
    6, 11, 13, 20, 27, 28, 33, 46, 51, 52, 80, 83, 91, 95, 147, 148, 171,
    189, 208, 236, 241, 242, 244, 249, 269, 271, 274, 280, 284, 285, 292,
    303, 315, 331, 334, 346, 356, 380, 382, 385, 392, 394, 409, 418, 427,
    431, 437, 439, 441, 453, 468, 478, 480, 481, 486, 499, 507, 514, 523,
    542, 556, 557, 566, 574, 583,
]


def prices(path, divisor):
    data = [line.rsplit(maxsplit=1) for line in (BASE/path).read_text().splitlines()]
    assert [s for s, n in data] == NAMES
    return [Q(int(n), divisor) for s, n in data]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def strict_floor(n, digits=15):
    # n is in units of 1/U. Return an integer strictly below n*10^digits/U.
    return (n * 10**digits - 1) // U


def primal(pool, name, support):
    keep = [i for i, t in enumerate(NAMES) if t != OMIT.get(name)]
    n = len(keep)+1
    assert len(support) == len(set(support)) == n and all(0 <= k < len(pool) for k in support)
    chosen = [pool[k] for k in support]
    matrix = [[I(1)]*(n+1)] + [[c[0][k] for c in chosen]+[I(0)] for k in keep]
    x = solve(matrix)
    assert min(v.lo for v in x) > 0
    assert max(v.hi-v.lo for v in x) < U//10**20
    for row in zip(*(c[2] for c in chosen), strict=True):
        assert dot(x, row).lo > 0
    g = dot(x, [c[1] for c in chosen])
    if name in OMIT:
        missing = dot(x, [c[0][NAMES.index(OMIT[name])] for c in chosen])
        assert g.hi < 0 and (missing.lo > 0 or missing.hi < 0)
        if name == 'no-score':
            assert -10445945*U//10**9 < missing.lo <= missing.hi < -10445944*U//10**9
    elif name == 'no-square':
        assert g.lo > 0
    elif name == 'tight':
        assert 644255819095*U//10**15 < g.lo <= g.hi < 644255819096*U//10**15
        # Solve A^T y = g on the proposed support. This gives an exact dual
        # attaining equality there. Require strict slack at every unused column.
        dual = solve([[I(1), *c[0], c[1]] for c in chosen])
        assert dual[0].lo <= g.hi and g.lo <= dual[0].hi
        slack, idx = min(((c[1]-dot(dual, [I(1), *c[0]])).lo, i)
                         for i, c in enumerate(pool) if i not in support)
        print(f'Smallest unused lower bound at {idx}, slack > {strict_floor(slack)}/10^15')
        assert slack > 7349264939*U//10**15
    else:
        assert name == 'replacement' and -26821*U//10**15 < g.lo <= g.hi < -26820*U//10**15
    print(f'{name:17} {n} weights, min > {strict_floor(min(v.lo for v in x), 12)}/10^12, '
          f'g_J in [{g.lo*10**15//U}, {-(-g.hi*10**15//U)}]/10^15')


def main():
    if not __debug__:
        raise RuntimeError('Run without -O')
    pool = []
    for src, t, count in [('atoms', None, 167), ('refit', 17, 209), ('third', 9, 209)]:
        states = geometry(t)
        assert len(states) == (33 if t else 23)
        lines = (BASE/(src+'.txt')).read_text().splitlines()
        assert len(lines) == count
        for line in lines:
            s, m, *d = map(int, line.split())
            assert 0 < s < len(states)
            if len(pool) == 481:
                ray = (states[s], m, d)
            pool.append(column(states[s], m, d))

    beta = prices('prices.txt', 10**9)
    norm = 1 + sum(map(abs, beta))
    assert norm < 4538
    bound, index = min(((c[1]+dot(beta, c[0])).lo, i) for i, c in enumerate(pool))
    assert bound > 644255694374*U//10**15 and bound > U*norm*Q('1.41e-7')
    print(f'585 columns, min lower endpoint at {index}, excess > {strict_floor(bound)}/10^15')
    records = [line.split() for line in (BASE/'supports.txt').read_text().splitlines()]
    records.append(['no-score', *NO_SCORE])
    assert sorted(x[0] for x in records) == sorted([*OMIT, 'tight', 'no-square'])
    for name, *indices in records:
        primal(pool, name, list(map(int, indices)))

    lo, hi, *ids = (BASE/'ray-support.txt').read_text().split()
    assert Q(lo) == Q('116.106883') and Q(hi) == Q('116.106884')
    support = list(map(int, ids))
    assert 585 in support and 481 not in support
    primal(pool+[column(*ray, Q(lo))], 'replacement', support)
    end = column(*ray, Q(hi))
    base = pool[481]
    # Check the limiting probabilities directly, including the ray beyond 132.
    C0, C1 = end[4], base[4]
    assert 0 < C0 < C1 and end[1].lo == base[1].lo and end[1].hi == base[1].hi
    a0, a1 = end[3], base[3]
    assert a0.keys() == a1.keys()
    delta = {i: a1[i]-a0[i] for i in a0}
    assert min(a0[i] + delta[i]*C1/(C1-C0) for i in a0) >= 0
    gamma = prices('ray-prices.txt', 10**14)
    assert gamma[-2] < 0
    lower, idx = min(((c[1]+dot(gamma, c[0])).lo, i) for i, c in enumerate(pool+[end]))
    assert lower > 6929*U//10**15
    tangent = [x-y for x, y in zip(base[0], end[0], strict=True)]
    tangent[-2] = -sum(delta[i]*ln(a0[i]) for i in a0)
    derivative = dot(gamma, tangent)
    assert derivative.lo > 28722064657944*U//10**15
    print(f'Ray, min lower endpoint at {idx}, excess > {strict_floor(lower)}/10^15, '
          f'derivative > {strict_floor(derivative.lo)}/10^15')


if __name__ == '__main__':
    main()
