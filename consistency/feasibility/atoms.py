"""Joint radius-two atoms. Python integers and Fractions only in the count."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("assertions required")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint"))
from projection import O, X, axes, add, child, move, neg, orders, queries


def norm(x):
    return sum(map(abs, x))


def offsets(frame):
    return tuple(move(frame, d) for d in (0, 2, 3, 4, 5))


steps = offsets(axes)


def build(rule=None):
    # The second coordinate in each key is a mask of missing sites.
    # With a rule, the first coordinate tracks the original short history.
    initial = (0, frozenset({neg(X)}))
    keys = [initial]
    states, arcs = [], []
    for h, holes in keys:
        last = base_states[h][0] if rule else h
        states.append((last, holes))
        exits = {}
        deleted = set(holes) | {O}
        for digit in orders[last]:
            i = move(axes, int(digit))
            if i in holes:
                continue
            frame, a = child(axes, last, int(digit))
            gone = set()
            for y in deleted:
                z = add(y, neg(i))
                if norm(z) <= 2:
                    gone.add(tuple(sum(u*v for u, v in zip(z, axis)) for axis in frame))
            index = a
            if rule:
                index = base_arcs[h][a]
                assert base_states[index][0] == a
                if index in rule:
                    site = rule[index]
                    assert norm(site) == 2 and norm(add(X, site)) == 3
                    gone.add(site)
                assert base_states[index][1] <= gone
            nxt = index, frozenset(gone)
            if nxt not in keys:
                keys.append(nxt)
            exits[a] = keys.index(nxt)
            deleted.add(i)
        arcs.append(exits)
    assert all(0 not in e.values() for e in arcs)
    return states, arcs


base_states, base_arcs = build()
assert len(base_states) == 23
states, arcs = base_states.copy(), base_arcs.copy()


def configure(rule):
    states[:], arcs[:] = build(rule)
    geometry.cache_clear()


def selections(symbols):
    return [tuple(a for a in symbols if t >> a & 1) for t in range(32)
            if not t & ~sum(1 << a for a in symbols)]


@lru_cache(None)
def geometry(s):
    last, holes = states[s]
    row = arcs[s]
    first = {steps[i] for i in row}
    second = {}
    for i, j in row.items():
        f, a = child(axes, last, 0 if not i else i+1)
        assert a == i
        second[i] = {k: add(steps[i], x) for k, x in enumerate(offsets(f))
                     if add(steps[i], x) not in holes}
        assert set(second[i]) == set(arcs[j])
    shell = sorted(set().union(*(set(nb.values()) for nb in second.values())))
    assert all(norm(x) == 2 for x in shell)
    present = first | {O} | set(shell)
    routes = {(i, x) for _, i, _, x in queries(axes, last, present)}
    return first, second, shell, routes


class Region:
    """Enumerate interior configurations. Sum the free outer bits analytically."""
    def __init__(self, data):
        s, mixing, *fields = data
        assert 1 <= s < len(states) and 1 <= mixing < 256
        self.s = s
        self.first, self.second, shell, self.routes = geometry(s)
        assert len(fields) == len(shell)*3
        for lo, hi, r in zip(*[iter(fields)]*3):
            assert 32 <= lo <= hi <= 256 and 1 <= r <= 255
        self.index = {x: k for k, x in enumerate(shell)}
        self.interior = self.first | {O}
        self.records = []
        for a in selections(arcs[s]) + [None]:
            taken = {O} if a is None else {steps[i] for i in a}
            blocked = {x for x in shell if any(norm(add(x, neg(i))) == 1 for i in taken)}
            for l, mass in enumerate([256-mixing, mixing]):
                # Integer numerator over the common factor 256 * 512**len(shell).
                mean = 0
                for k, x in enumerate(shell):
                    bit = fields[3*k+l]
                    if x in blocked:
                        mass *= 512-bit
                    else:
                        mass *= 512
                        mean += fields[3*k+2]*bit
                self.records.append((taken, blocked, l, mass, mean))
        self.fields = fields
        self.full = self.count(set())
        self.p = F(self.count(set(), {O})[0], self.full[0])
        self.C = self.mean(self.count(set(), {O}))-self.mean(self.count({O}))
        assert self.C > 0 and F(1, 33) <= self.p <= F(1, 2)

    def count(self, vac, occ=frozenset()):
        assert not vac & occ
        inside_v, inside_o = vac & self.interior, occ & self.interior
        outside_v, outside_o = vac - inside_v, occ - inside_o
        z = y = 0
        for taken, blocked, l, mass, mean in self.records:
            if inside_v & taken or not inside_o <= taken or outside_o & blocked:
                continue
            for x in outside_v - blocked:
                k = self.index[x]*3
                q = self.fields[k+l]
                mass = (mass//512)*(512-q)
                mean -= q*self.fields[k+2]
            for x in outside_o:
                k = self.index[x]*3
                q = self.fields[k+l]
                mass = (mass//512)*q
                mean += (512-q)*self.fields[k+2]
            z += mass
            y += mass*mean
        return z, y

    @staticmethod
    def mean(count):
        return F(count[1], count[0])

    def score(self, vac):
        return (self.mean(self.count(vac))-self.mean(self.full))/self.C

    def moment(self, vac, occ, parent):
        z, y = self.count(vac, occ)
        p = F(z, parent[0])
        derivative = (F(y, parent[0])-p*self.mean(parent))/self.C
        return p, derivative

    def evaluate(self):
        """Returns all coefficients of one column including both signs of transport."""
        row, p = arcs[self.s], self.p
        out = {}
        def put(key, value):
            out[key] = out.get(key, 0) + value
        def transfer(degree, labels, vac, mass, z, y):
            for sub in selections(labels):
                if not sub:
                    continue
                k = sum(1 << i for i in sub)
                prob, deriv = self.moment(vac, {labels[i] for i in sub}, mass)
                put(('P', k), z*prob)
                put(('D', k), y*deriv)
                if degree == 4 and k == 2:
                    put(('P4', k), z*prob)
                if degree == 4 and k == 17:
                    put(('D4', k), y*deriv)
        transfer(len(row), {i: steps[i] for i in row}, set(), self.full, 1, 1)
        put(('state', self.s), 1)
        put('norm', 1)
        put('p', p)
        put('five', int(len(row) == 5))
        put('squares', len(self.routes))
        put('J', int(len(self.routes) < 5+3*(len(row) == 5)))
        put('low', int(len(row) <= 3))
        put('degree', len(row))
        put('logp', ln(p))
        put('logshift', ln(p))
        put('log2shift', ln(p)**2)
        put('cubeshift', p**3)
        put('score', ln(p))
        put('L', ln(p/(1-p)))
        vac = {O}
        prev = None
        for i, j in row.items():
            site = steps[i]
            e = self.count(vac)
            next_vac = vac | {site}
            e0 = self.count(next_vac)
            pi = 1-F(e0[0], e[0])
            a = (self.mean(e0)-self.mean(e))/self.C
            b = self.moment({O}, {site}, self.count({O}))[0]
            assert 0 < a < 1 and F(1, 33) <= pi <= b <= F(1, 2)
            put('score', -a*ln(a))
            put('logshift', -a*ln(pi))
            put('log2shift', -a*ln(pi)**2)
            put('cubeshift', -a*pi**3)
            put('Hshift', -a*ln(a))
            put('Qshift', a*a)
            put('B', ln(b/pi))
            put('gap', b-pi)
            put('L', -ln(1-b))
            put(('state', j), -a)
            put(('step', self.s, i), a)
            put(('exit', i), a)
            nb = self.second[i]
            transfer(len(nb), nb, vac, e, -a, pi)
            if prev is not None:
                v = prev
                x = add(v, site)
                if (v, x) in self.routes:
                    q, dq = self.moment(vac, {x}, e)
                    qt, dqt = self.moment(next_vac, {x}, e0)
                    _, dpi = self.moment(vac, {site}, e)
                    assert q == (1-pi)*qt and dq == (1-pi)*dqt - dpi*qt
            prev = site
            prefix = set(next_vac)
            prob = 0
            for k in arcs[j]:
                x = nb[k]
                u, w = self.count(prefix), self.count(prefix | {x})
                px = 1-F(w[0], u[0])
                mass = pi*(self.mean(u)-self.mean(w))/self.C
                assert mass > 0 and F(1, 33) <= px <= F(1, 2)
                prob += mass
                put(('step', j, k), -mass)
                put('Hshift', mass*ln(mass/a))
                put('Qshift', -mass*mass/a)
                if (site, x) in self.routes:
                    put('A', pi*px)
                    put('theta', mass)
                prefix.add(x)
            assert prob == a
            vac = next_vac
        assert sum(out['exit', i] for i in row) == 1
        return out


# Natural log within 2^-220 on the checked arguments.
UNIT = 1 << 256


def local_log(a, b):
    assert 0 < b <= a <= 2*b
    v = UNIT*(a-b)//(a+b)
    v2 = v*v//UNIT
    term, total = v, 0
    for j in range(1, 161, 2):
        total += term//j
        term = term*v2//UNIT
    return 2*total


LOG_TWO = local_log(2, 1)


def ln(r):
    a, b = r.numerator, r.denominator
    assert 0 < a and b > 0
    q = a.bit_length()-b.bit_length()
    a <<= max(0, -q)
    b <<= max(0, q)
    if a < b:
        a *= 2
        q -= 1
    assert abs(q) <= 64
    return F(q*LOG_TWO + local_log(a, b), UNIT)
