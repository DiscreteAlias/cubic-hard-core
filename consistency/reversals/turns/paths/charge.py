"""Potential bound for four arms and at least nine two-edge paths."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise ArithmeticError("enable assertions")

# Reuse the pinned drift polynomial and unweighted interior enumeration.
core = run_path(str(Path(__file__).resolve().parents[1] / "cores" / "check.py"))
steps, neighbors, mask, tally = (core[k] for k in ("steps", "neighbors", "mask", "tally"))
O, Y, A, z = (core[k] for k in ("O", "Y", "A", "z"))
assert core["q"] == 184320
bound = 184600
baseline = 41214
ordinary, special = 412800, 42500
grandparent = (-1, -1, 0)
total = covered = 0
exceptions = []
for hole in steps[:5]:
    arms = set(steps[:5]) - {hole}
    shell = set().union(*(neighbors(a) for a in arms)) - {O, grandparent}
    contacts = {p: mask(neighbors(p) & arms) for p in shell}
    sizes = Counter(contacts.values())
    assert all(k.bit_count() in (1, 2) for k in sizes)
    if hole == Y:
        assert {p for p in shell if contacts[p] in (8, 12)} == A
        assert {p for p in shell if contacts[p] == 4} == {z}
        assert sorted(contacts[p] for p in A) == [8, 8, 8, 12]
        assert sum(contacts[p].bit_count() for p in A) == 5
        assert len(neighbors(z) - (arms | set().union(*(neighbors(a) for a in A)))) <= 4
    for ns in product(*(range(n+1) for n in sizes.values())):
        profile = tuple(sorted(k for k, n in zip(sizes, ns, strict=True) for _ in range(n)))
        d, *old = tally(profile, mask(arms))
        total += 1
        for l, e in enumerate(old, 1):
            value = e + (bound-core["q"])*d
            if value > 0:
                exceptions.append((hole, l, profile, d, value))
            if hole == Y and l == 3 and profile.count(8) == 3 and 12 in profile:
                covered += 1
                m = int(4 in profile)
                assert value <= baseline - special*m - ordinary*(len(profile)-4-m)
            else:
                assert value <= 0
assert exceptions == [(Y, 3, (8, 8, 8, 12), 120, baseline)]
assert ordinary == 12900*32 and F(special,16) < 12900
# Four paths outside A. At most one uses z. Others cost >=12900 per path.
assert 3*12900 + F(special,16) > baseline
assert F(bound,5268) > 35
print(total, "free profiles x 4 incoming symbols,", covered, "profiles containing the core at (Y,3)")
print("Excess at core", baseline, "minimum expected charge", 3*12900+F(special,16))
print("Potential at most -184600 PASS")
