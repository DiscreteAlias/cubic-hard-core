"""An associated two-field law with a forbidden physical conditional odds."""
from fractions import Fraction as F
from itertools import combinations

from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'feasibility'))
from ordinary import O, add, arcs, geometry, load, neg, norm, states, steps

if not __debug__:
    raise RuntimeError("assertions required")

s = arcs[0][2]
assert states[s] == (2, frozenset({(-1, 0, 0), (-1, -1, 0), (-1, 0, 1), (-1, 1, 0)}))
assert tuple(arcs[s]) == (2, 0, 4, 3, 1)
shell = set(geometry(s)[2])
ordinary = {(-1, 0, -1), (0, -1, 1), (0, 0, 2), (1, -1, 0)}
assert ordinary <= shell and len(shell) == 14
soft = shell-ordinary
inner = set(steps) | {O}
sites = inner | shell


def adjacent(x, y):
    return norm(add(x, neg(y))) == 1


def mass(occupied=frozenset(), vacant=frozenset()):
    assert not occupied & vacant and occupied | vacant <= sites
    total = F(0)
    for taken in [{O}] + [{x for j, x in enumerate(steps) if (m >> j) & 1}
                          for m in range(32)]:
        if taken & vacant or not (occupied & inner) <= taken:
            continue
        allowed = {x for x in shell if not any(adjacent(x, y) for y in taken)}
        if not (occupied & shell) <= allowed:
            continue
        free = allowed-vacant-occupied
        for coefficient, field in ((1, F(1)), (369, F(1, 16))):
            total += (coefficient*field**len(occupied & soft)
                      * 2**len(free & ordinary) * (1+field)**len(free & soft))
    return total


z = mass()
p = mass({O})/z
assert F('.24305') < p < F('.24306')
potential = sum(c*mass({x for j, x in enumerate(steps) if mask >> j & 1})
                for mask, c in load()[2, 5].items())/z
assert 229 < potential < 230
prefix = {O}
children = []
for i in arcs[s]:
    children.append(mass({steps[i]}, prefix) / mass(vacant=prefix))
    prefix.add(steps[i])
odds = F(1)
for t in children:
    odds *= 1-t
assert p/(1-p) == odds
cap = p*sum(children)
assert F('.245697') < cap < F('.245698')

# All allowed flip odds and the elementary positive-lattice inequalities.
w = [1+369*F(1, 16)**k for k in range(len(soft)+1)]
for a, b in zip(w, w[1:]):
    assert a/16 < b < a
for a, b, c in zip(w, w[1:], w[2:]):
    assert a*c > b*b
for x in soft:
    assert 6-sum(adjacent(x, v) for v in inner) >= 4

x, y = (0, -2, 0), (0, -1, 0)
assert x in soft and {v for v in sites if adjacent(v, x)} == {y}
pins = {(0, 1, 1), (1, 0, -1)}
assert pins <= soft and all(norm(add(x, neg(v))) == 4 for v in pins)


def ratio(fixed):
    return mass(fixed | {x}, {y}) / mass(fixed, {x, y})


assert F('.296') < ratio(set()) < F('.297')
assert F('.98413') < ratio(pins) < F('.98414')
assert F('.98413') > F(32, 33)
far = [v for v in shell if norm(add(x, neg(v))) == 4]
pairs = list(combinations(far, 2))
assert len(pairs) == 45
failures = sum(F(32, 33) < ratio(set(pair)) < 1 for pair in pairs)
assert failures == 28
print('V between 229 and 230, cap between .245697 and .245698 PASS')
print('Two remote occupied pins, forbidden odds in (.98413,.98414) PASS')
print('Forbidden odds for', failures, 'of', len(pairs), 'remote pairs')
