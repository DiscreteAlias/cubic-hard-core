"""Exact entropy tilt and joint-odds polynomial, all 34 exceptional geometries."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise ArithmeticError("enable assertions")
catalog = run_path(str(Path(__file__).with_name("contacts.py")))["catalog"]


def arm_prices(exits, i, k, m):
    dk, dm = len(exits[k]), len(exits[m])
    assert m == i+1 and k == m+1 and len(exits[i]) == 1
    assert len(exits[m] & exits[k]) == 1 and not exits[m] & exits[i]
    assert exits[i] <= exits[k]
    c, C = {(3, 3): (F(320, 63), F(27, 2)), (3, 2): (F(32, 7), 26),
            (4, 2): (F(576, 65), 26)}[dk, dm]
    A = F(64, 5) if dm == 3 else F(23)
    D, eta = 2**(dk-1), 4 if dk == 3 else 7
    assert C*(1-c/100) >= A
    assert (D+F(D, 2*D+1))/(1+F(1, 2**dm)) <= eta
    assert (100*A).denominator == 1
    assert F(2, 7)**100 * F(3, 2)**(int(100*A)-eta) >= 40**100 * 64**(eta+1)
    # Less extreme response ratios still imply a strictly positive tilt.
    cutoff = {(3, 3): 12, (3, 2): 8, (4, 2): 14}[dk, dm]
    rate = C*(1-c/cutoff)-F(eta, cutoff)
    power = rate.denominator*cutoff
    assert (rate*power).denominator == 1
    assert (F(2, 7)**power * F(3, 2)**int(rate*power)
            >= F(33, 32)**power * 64**((eta+1)*(power//cutoff)))
    w = [F(len(e)) for e in exits]
    w[i] = F(2, 7)
    w[m] = (dm-1)*F(3, 2)+F(1, 64)
    w[k] = F(dk, 64)
    assert sum(w) <= F(27, 5)
    return tuple(w)


def coefficients(key, w):
    # A column represents one set of unblocked shell sites.
    Z = [[sum(1 << sum((u >> a) & 1 for a, mask in enumerate(key) if not mask & arms)
              for arms in range(0, 16, 1 << j)) for u in range(32)] for j in range(5)]
    p = {(i,): 9*448*(Z[0][i]+Z[4][i]) for i in range(32)}
    b = {(i,): Z[4][i] for i in range(32)}
    for j in range(4):
        beta = 25*448*w[j]
        assert beta.denominator == 1
        t = Z[j]
        loss = [int(beta)*(x-y) for x, y in zip(t, Z[j+1])]
        new_p, new_b = {}, {}
        minimum, checked = None, 0
        for terms in combinations_with_replacement(range(32), j+2):
            # Each distinct variable can supply the linear factor exactly once.
            a = d = 0
            for n, i in enumerate(terms):
                if n and terms[n-1] == i:
                    continue
                u = terms[:n]+terms[n+1:]
                a += p[u]*t[i]-b[u]*loss[i]
                d += b[u]*t[i]
            if j == 3:
                assert a > 0
                checked += 1
                if minimum is None or a < minimum:
                    minimum = a
            else:
                new_p[terms], new_b[terms] = a, d
        p, b = new_p, new_b
    assert checked == comb(36, 5) == 376992
    return minimum


families = Counter()
for tag, ell, hole, arms, exits, i, k, m in catalog():
    if tag:
        continue
    key = tuple(sorted(sum(1 << j for j, e in enumerate(exits) if x in e)
                       for x in set.union(*exits)))
    assert len(key) == 5
    families[key, arm_prices(exits, i, k, m)] += 1
assert sorted(families.values()) == [4, 6, 10, 14]
for (key, w), count in sorted(families.items()):
    deg = tuple(sum((mask >> j) & 1 for mask in key) for j in range(4))
    print(deg, "contacts", key, "count", count, "minimum", coefficients(key, w))
print("34 geometries, 1507968 strictly positive coefficients, tilt and 9/25 bound PASS")
