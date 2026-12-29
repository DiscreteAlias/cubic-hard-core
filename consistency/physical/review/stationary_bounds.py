"""Exact tests for stationary paths at activity one. Python 3.11+, standard library."""
import hashlib
import sys
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")


# Arithmetic of polynomials, coefficients in ascending degree.
def add(*polys):
    total = [F(0)] * max(map(len, polys))
    for poly in polys:
        for i, a in enumerate(poly):
            total[i] += a
    return total


def multiply(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def compose_affine(p, a, b):
    """Return p(a + b x)."""
    out = [p[-1]]
    for c in reversed(p[:-1]):
        out = add([c], multiply(out, [a, b]))
    return out


def positive(p, left, right, depth=4):
    """Certify strict positivity by Bernstein coefficients and midpoint splits."""
    n = len(p)-1
    c = compose_affine(p, left, right-left)
    initial = [sum(c[j]*F(comb(i, j), comb(n, j)) for j in range(i+1))
               for i in range(n+1)]

    def subdivide(row, remaining):
        if min(row) > 0:
            return 1
        assert remaining > 0
        lo, hi = [], []
        while row:
            lo.append(row[0])
            hi.append(row[-1])
            row = [(a+b)/2 for a, b in zip(row, row[1:])]
        return (subdivide(lo, remaining-1) +
                subdivide(hi[::-1], remaining-1))

    return subdivide(initial, depth)


def upper_mean():
    cutoff, alpha, split = F("0.2415"), F(27, 5), F("0.11")
    exp_lower = compose_affine([F(1, factorial(k)) for k in range(12)],
                               alpha*cutoff, -alpha)
    t_lower = [0] + [F(1, k) for k in range(1, 13)]
    coeff = [F(2, k) if k % 2 else 0 for k in range(22)]
    coeff[21] /= 1 - (1-2*split)**2
    r_upper = compose_affine(coeff, 1, -2)
    counts = [positive(exp_lower, 0, F(1, 2))]
    for h in (t_lower, [F(2, 5)]):
        base = multiply(h, exp_lower)
        small = add(base, [0, -2])
        if h == t_lower:
            assert small[0] == 0
            small = small[1:]  # Divide by p, which is strictly positive.
        counts.append(positive(small, 0, split))
        large = add(base, multiply([0, -1], r_upper))
        counts.append(positive(large, split, F(1, 2)))
    assert counts == [1, 1, 5, 1, 2]
    print("Mean occupation < 0.2415. Bernstein intervals:", *counts)


SCALE = 10**7
CAP = (0, 1715730, 2117852, 2299808, 2403682, 2470880)


def scalars():
    for d in range(1, 6):
        c = F(CAP[d], SCALE)
        assert (d-c)**(d+1) <= c*(d+1)**(d+1)
    assert all(a < b for a, b in zip(CAP, CAP[1:]))
    a = max(F(d*CAP[d], SCALE) for d in range(5))
    b = F(5*CAP[5], SCALE)
    assert a == F(".9614728") < 1 < F("1.23544") == b
    assert a**844 * b**156 < 1
    q, z = F(924, 1000), F(4, 5)
    assert q**1000 < z**354
    assert q**40000 < z**14169
    assert 1-2*F(14169, 40000) == F(".29155")
    print("Original scalar implications pass. Signed threshold < 0.29155",
          "(conditional on signed rows).")


# Moving-frame directions 0,1,2,3,4,5 denote +x,-x,+y,-y,+z,-z.
DIR = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
ORDER = ("05342", "03542", "30542", "04352", "04532")


def update(blocked, previous, d):
    """Translate and express in the child's frame. Forget offsets past radius 3."""
    symbol = (0, None, 1, 2, 3, 4)[d]
    assert symbol is not None and DIR[d] not in blocked
    out = set()
    for u in blocked:
        v = tuple(a-b for a, b in zip(u, DIR[d]))
        if sum(map(abs, v)) > 3:
            continue
        if symbol:
            x = v[d//2] * (-1 if d % 2 else 1)
            z = v[3-d//2]
            if (32262998 >> (5*previous + symbol)) & 1:
                z = -z
            v = (x, v[0], z)
        out.add(v)
    assert DIR[1] in out and (0, 0, 0) not in out
    return symbol, frozenset(out)


def local_graph():
    # Even at a start deep in a recursion we may forget all but the back site.
    states = [(s, frozenset([DIR[1]])) for s in range(5)]
    index = {state: i for i, state in enumerate(states)}
    graph = []
    for previous, absent in states:  # Includes all states appended below.
        row = []
        blocked = set(absent)
        blocked.add((0, 0, 0))
        for digit in ORDER[previous]:
            d = int(digit)
            if DIR[d] not in blocked:
                nxt = update(blocked, previous, d)
                if nxt not in index:
                    index[nxt] = len(states)
                    states.append(nxt)
                row.append(index[nxt])
            blocked.add(DIR[d])
        graph.append(row)
    assert len(graph) == 770
    assert [sum(len(row) == d for row in graph) for d in range(6)] == [
        0, 5, 17, 121, 344, 283]
    return graph


def memory_eight(path):
    """Optional stronger test on the repository's memory-8 multiset graph."""
    data = Path(path).read_bytes()
    digest = "bdd91f52a83b98dcdfb481743f5f230e07767fccc25df4ad11b83f9b6204af09"
    assert hashlib.sha256(data).hexdigest() == digest
    n, *lines = data.splitlines()
    assert int(n) == len(lines) == 29254
    graph = []
    for line in lines:
        degree, *row = map(int, line.split())
        assert 0 <= degree == len(row) <= 5
        assert all(0 <= j < len(lines) for j in row)
        graph.append(row)
    return graph


def verify(graph, q, tilt=None):
    """Find positive integer weights. Verify the chosen rational bound directly."""
    if tilt is None:
        scale = 1
        coeff = [1]*6
    else:
        scale = SCALE*tilt.denominator
        coeff = [c*tilt.denominator for c in CAP[:5]] + [CAP[5]*tilt.numerator]

    def propose(row):
        total = sum(w[j] for j in row)
        val = coeff[len(row)]*total
        if len(row) == 5 and coeff[4] > coeff[5]:
            val = max(val, coeff[4]*(total-min(w[j] for j in row)))
        return val

    w = [10**12]*len(graph)
    for _ in range(40):
        v = [propose(row) for row in graph]
        top = max(v)
        w = [1 + 10**12*y//top for y in v]

    # Independent final pass over every possible retained degree.
    assert min(w) > 0
    for i, row in enumerate(graph):
        total = 0
        for d, v in enumerate(sorted((w[j] for j in row), reverse=True), 1):
            total += v
            assert q.denominator*coeff[d]*total <= q.numerator*scale*w[i]


def bounds(graph, growth, low, high):
    verify(graph, F(growth[0]))
    assert F(growth[0])*F(growth[1]) < 1
    for t, q, cutoff in (low, high):
        t, q, cutoff = F(t), F(q), F(cutoff)
        verify(graph, q, t)
        assert q**cutoff.denominator < t**cutoff.numerator
    assert F(low[0]) < 1 < F(high[0])
    print(f"{len(graph)} rows. Mean occupation > {growth[1]}. "
          f"{low[2]} < five-child frequency < {high[2]}.")


if __name__ == "__main__":
    if len(sys.argv) > 2:
        raise SystemExit("Usage: python3 stationary_bounds.py [E2.txt]")
    scalars()
    upper_mean()
    bounds(local_graph(), ("4.418", "0.2263"),
           (".782", ".9508", "0.205"), ("2", "1.7665", "0.821"))
    if len(sys.argv) == 2:
        bounds(memory_eight(sys.argv[1]), ("4.366", "0.229"),
               (".795", ".94729", "0.236"), ("2", "1.741", "0.800"))
