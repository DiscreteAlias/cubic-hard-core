"""A conditional bound for the coefficient after the symbol pair (0,2)."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path

if not __debug__:
    raise RuntimeError("assertions required")


def bits(row):
    ans = [0]
    for b in row:
        ans += [i | b for i in ans]
    return ans


def distance(x, y=(0, 0, 0)):
    return sum(abs(i-j) for i, j in zip(x, y))


def mask(x, sites):
    return sum(1 << j for j, y in enumerate(sites) if distance(x, y) == 1)


steps = [(1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1)]
# Moving frame at the destination. The previous symbol 0 and turn 2
# remove the back site, three visible second-shell sites and access to -2X.
gone = {(-2,0,0), (-1,-1,0), (-1,1,0), (-1,0,1)}
shell = [p for p in product(range(-2, 3), repeat=3) if distance(p) == 2 and p not in gone]
assert len(shell) == 14
outside = [p for p in product(range(-3, 4), repeat=3) if distance(p) == 3]
touch = [mask(p, shell) for p in outside]
A = mask(steps[1], shell)
assert A == 4544
at_A = bits([1 << j for j in range(14) if A >> j & 1])
others = bits([1 << j for j in range(14) if not A >> j & 1])
blocked = bits([mask(p, shell) for p in steps])
prefix = [0, 4, 5, 21, 29, 31]


def counts(free):
    star = [1 << (free & ~s).bit_count() for s in blocked]
    e = [sum(v for i, v in enumerate(star) if not i & m) for m in prefix]
    n = -200206 * (e[0]+e[5])
    n += 994072 * sum(v for i, v in enumerate(star) if i & 2)
    n -= 483356 * sum(v for i, v in enumerate(star) if i & 8)
    return (*e, n)


table = [counts(f) for f in range(1 << 14)]
scale = 10**8


def tangent(xx, k, c):
    x = [F(1)] + [F(v, scale) for v in xx]
    q = [b/a for a, b in zip(x, x[1:] + [F(c, scale)])]
    # The tangent error is a positive definite tridiagonal form.
    # Use y_{i+1}/y_i <= 32/33, which holds even after the earlier deletions.
    pivot = F(1)
    for i in range(2, 6):
        pivot = 1 - F(8, 33) / (q[i] * pivot)
        assert pivot > 0
    g = [(q[i-1] - q[i]) / x[i] for i in range(1, 6)]
    offset = sum(q)+F(c, scale)-5-sum(b*t for b, t in zip(g, x[1:]))
    # Replace each coefficient multiplying a nonnegative count by a lower bound.
    # The extra 2*delta follows from 1+1/y_5 >= 2.
    offset += F(2*20, scale)
    return [v.numerator * 10**14 // v.denominator for v in (offset, *g)] + [-k]


def check(index, fixed, *row):
    assert fixed == at_A[index] and fixed.bit_count() >= 2
    k, c = row[-2:]
    assert 0 < k < 16400000 and c+20 < 24648600
    if index == 15:
        assert c+20 < 24632500
    # For V >= -4000 handle y_5 <= (161/200)^5 from the same tangent.
    assert F(c+20,scale) + F(k,scale)*F(4,1000)*F(161,200)**5 < F(2467,10000)
    dual = tangent(row[:5], k, c)
    score = [sum(a*b for a,b in zip(dual, v)) for v in table]
    ext = bits([j for j in touch if j & fixed])
    n = len(ext)
    worst = None
    for other in others:
        f = other | fixed
        a = [score[f & ~s] for s in ext]
        step = 1
        while step < n:
            for start in range(0, n, 2*step):
                for j in range(start, start+step):
                    a[j+step] += a[j]
            step *= 2
        v = min(a)
        if worst is None or v < worst:
            worst = v
    print("pattern", index, "cases", n*len(others), "minimum", worst, flush=True)
    assert worst > 0
    return n*len(others)


if __name__ == "__main__":
    # With at most one shell neighbor of the last queried site, p_last >= 1/3.
    c = F(244, 1000)
    p = F(1, 3)
    assert 1+c < 6*p and (1-p)*((4+p-c)/5)**5 < c
    # Above this value, use the AM-GM envelope on the ordered vacancies.
    q = F(161,200)
    assert 5 - 6*q - q**6 < 0 and 5*q**5*(1-q)/(1+q**5) < F(2467,10000)
    rows = [list(map(int, line.split())) for line in
            Path(__file__).with_name("tables.txt").read_text().splitlines()]
    assert [r[0] for r in rows] == [i for i in range(16) if i.bit_count() >= 2]
    assert all(len(r) == 9 for r in rows)
    total = sum(check(*r) for r in rows)
    assert total == 10747904
    print("Total cases", total)
    print("Conditional bounds 0.246486 and 0.246325, and 0.2467 at -4000 PASS")
