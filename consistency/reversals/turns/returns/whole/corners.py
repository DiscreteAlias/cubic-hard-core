"""Joint vacancy inequalities for complete physical turns at unit activity."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("enable assertions")
g = run_path(str(Path(__file__).resolve().parents[2] / "geometry" / "verify.py"))
ORDER, TOUCH, D, FRAME = (g[k] for k in ("ORDER", "TOUCH", "D", "FRAME"))
gamma = F(11153, 10000)
scale = 10**6
unit = F(1, scale)


def plain(d, r):
    if d == 0:
        return F(1, 32)
    c = [gamma]*r + [F(1)]*(d-r)
    lo, hi = F(0), F(1)
    def residual(t):
        return t**(d+1)/prod(c)+(d+1)*t-sum(c)
    assert residual(0) < 0 < residual(1)
    for _ in range(40):
        t = (lo+hi)/2
        if residual(t) > 0:
            hi = t
        else:
            lo = t
    assert residual(lo) <= 0 <= residual(hi)
    return (int(hi**(d+1)*scale/prod(c))+1)*unit


# The first two tests use a corner which is first on its later arm.
# The last test charges two second exits to two different later arms.
# (early marked count, later marked count, multiplicity, mu, early cap, late cap)
tests = [(2, 3, 1, 329, 238504, 264703),
         (3, 2, 1, 193, 250921, 253393),
         (3, 2, 2, 143, 247960, 252467)]
triples = list(product(range(3), repeat=3))


def polynomial(case, early, x):
    a, b, n, m, left, right = case
    r = a if early else b
    mu = F(m, 10000)
    q = prod(1-t for t in x)
    mass = q*(gamma*sum(x[:r])+sum(x[r:]))
    if early:
        return (1+q)*(left*unit+mu*sum(x[:n]))-mass
    num = x[0] if n == 1 else F(1, 2)-(F(1, 2)-x[0])*(1-x[2])
    return (1+q)*right*unit-mass-mu*num


def lines(i):
    return [[j for j, u in enumerate(triples)
             if all(k == i or u[k] == v[k] for k in range(3))]
            for v in triples if v[i] == 0]


strips = list(map(lines, range(3)))


def positive(case, early):
    # Scale initial nodal values on the cube [0,1/2]^3 by a common factor.
    data = [polynomial(case, early, [F(j, 4) for j in u]) * scale * 4**5
            for u in triples]
    assert all(y.denominator == 1 for y in data)
    data = list(map(int, data))
    for strip in strips:
        out = data.copy()
        for i, j, k in strip:
            out[i] = 2*data[i]
            out[j] = 4*data[j]-data[i]-data[k]
            out[k] = 2*data[k]
        data = out
    def split(a, depth):
        if min(a) > 0:
            return 1
        assert depth < 54
        l, r = a.copy(), a.copy()
        for i, j, k in strips[depth % 3]:
            l[i], l[j] = 4*a[i], 2*(a[i]+a[j])
            l[k] = r[i] = a[i]+2*a[j]+a[k]
            r[j], r[k] = 2*(a[j]+a[k]), 4*a[k]
        return split(l, depth+1)+split(r, depth+1)
    return split(data, 0)


def label(arms, exits, paid):
    kinds = {j: (len(exits[j]), len(paid[j])) for j in arms}
    for ii, j in enumerate(arms):
        for k in arms[ii+1:]:
            if exits[k][0] not in paid[j]:
                continue
            if (kinds[j], kinds[k]) == ((3, 2), (3, 3)):
                return 0
            if (kinds[j], kinds[k]) == ((3, 3), (3, 2)):
                return 1
    for ii, j in enumerate(arms):
        if kinds[j] != (3, 3):
            continue
        common = {exits[k][1] for k in arms[ii+1:]
                  if kinds[k] == (3, 2) and exits[k][0] not in paid[k]
                  and exits[k][1] in paid[j] and exits[k][1] in paid[k]}
        if len(common) == 2:
            return 2
    raise ArithmeticError("uncovered contacts")


def census():
    counts, cut, profiles = Counter(), Counter(), Counter()
    for l, hole in product(range(1, 5), range(5)):
        arms = [int(ch) for ch in ORDER[l] if int(ch) != hole]
        corner, cells = {}, {}
        for j in arms:
            others = set().union(*(g["neighbors"](D[k]) for k in arms if k != j))
            corner[j] = g["bits"](others) & TOUCH[j]
            frame = g["advance"](FRAME, l, j)
            cells[j] = [g["bits"]({g["add"](D[j], x)}) for x in g["directions"](frame)]
        seen = set()
        for top in g["claimed"](l, hole):
            s = top
            while s:
                mask, s = s, (s-1) & top
                if mask.bit_count() < 6 or mask in seen:
                    continue
                seen.add(mask)
                d = {j: (mask & TOUCH[j]).bit_count() for j in arms}
                paths = sum(d.values())
                if paths < 9:
                    continue
                def use(j):
                    if not j or d[j] > 3:
                        return 0
                    if d[j] == 3 and ((j == 1 and cells[j][0] & mask)
                                      or (j == 3 and cells[j][3] & mask)):
                        return 0
                    return corner[j] & mask
                paid = {j: use(j) for j in arms}
                if not any(paid.values()):
                    continue
                counts[paths] += 1
                key = tuple(sorted((d[j], paid[j].bit_count()) for j in arms))
                profiles[key] += 1
                if key == critical:
                    exits = {j: [cells[j][int(ch)] for ch in ORDER[j]
                                 if cells[j][int(ch)] & mask] for j in arms}
                    chosen = {j: set(x for x in exits[j] if paid[j] & x) for j in arms}
                    assert all(len(chosen[j]) == paid[j].bit_count() and
                               len(exits[j]) == d[j] for j in arms)
                    cut[label(arms, exits, chosen)] += 1
    return counts, cut, profiles


critical = ((3, 2), (3, 2), (3, 3), (5, 0))
g["classify"]()
counts, cut, profiles = census()
print("Sources by path count", sorted(counts.items()))
print("Total", sum(counts.values()), "profiles", len(profiles), "cuts", sorted(cut.items()))
assert sum(counts.values()) == 114969 and len(profiles) == 547
assert profiles[critical] == sum(cut.values()) == 25
upper = {k: plain(*k) for k in set().union(*profiles) | {(i, 0) for i in range(6)}}
for k in sorted(upper):
    print("Arm", *k, int(upper[k]*scale))
target = F(999982, 1000000)
other = max(sum(upper[k] for k in t) for t in profiles if t != critical)
print("Other profiles, millionths", int(other*scale))
assert other < target
for idx, case in enumerate(tests):
    a, b, n, m, left, right = case
    total = (left+n*right)*unit+upper[5, 0]+(2-n)*upper[3, 2]
    print("Cut", idx, "leaves", positive(case, True), positive(case, False),
          "total in millionths", int(total*scale))
    assert cut[idx] and total <= target
# Uncoupled trial for the critical profile. The marks are the first r entries.
def independent(values, r):
    q = prod(1-x for x in values)
    return q*(sum(values)+(gamma-1)*sum(values[:r]))/(1+q)

trial = 2*independent([F(334, 1000)]*2+[F(257, 1000)], 2)
trial += independent([F(3075, 10000)]*3, 3)+independent([F(208, 1000)]*5, 0)
print("Independent sample exceeds one by", int((trial-1)*scale), "millionths rounded down")
assert trial > F(10003, 10000)
assert 4*upper[5, 0] < target
assert upper[3, 0]+3*upper[5, 0] < F(97125, 100000)
print("Complete-turn inequalities PASS")

high, low = 5*upper[5, 0], 3*upper[5, 0]
assert high**7 * low**5 < 1
assert high**2 < (gamma*F(988, 1000)**2)**5
assert F(11, 10) < gamma*F(99312, 10**5)**2
print("Degree-count and first-return factors PASS")
