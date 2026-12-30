"""Check the entire contact table by forward histories and spin enumeration."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
import sys

if not __debug__:
    raise ArithmeticError("enable assertions")
base = Path(__file__).resolve().parent
audit = run_path(str(base.parent / "signed" / "review" / "reconstruct.py"))
axes = audit["X"], audit["Y"], audit["Z"]
arms, history, order, symbols, advance, norm, distance, add = [
    audit[k] for k in ("arms", "history", "order", "symbols", "advance", "norm",
                       "distance", "add")]


@cache
def prefix(ordered):
    # Enumerate all spins on four arms and five sites with the source vacant.
    z = [0]*5
    for a in range(16):
        for b in range(32):
            if any((a >> j) & 1 and b & mask for j, mask in enumerate(ordered)):
                continue
            for j in range(5):
                if a % (1 << j) == 0:
                    z[j] += 1
    return z


@cache
def exp_bounds(j):
    x = Fraction(j, 200)
    low = t = Fraction(1)
    for a in range(1, 37):
        t *= x/a
        low += t
    assert 0 <= j <= 555 and x/37 < Fraction(1, 12)
    return low, low+t/11


past = defaultdict(set)
for word in product(range(5), repeat=5):
    old = history(word)
    if old and word[-1]:
        past[word[-1]].add(old.removed)
sphere = [p for p in product(range(-2, 3), repeat=3) if norm(p) == 2]
expected = {}
for hole in range(5):
    active = set(arms)-{arms[hole]}
    contacts = {p: {j for j in active if distance(p, j) == 1} for p in sphere}
    for shell in combinations([p for p in sphere if contacts[p]], 5):
        total = sum(len(contacts[p]) for p in shell)
        if total < 9:
            continue
        sites = set(shell)
        exits = {j: {p for p in sites if j in contacts[p]} for j in active}
        for ell in range(1, 5):
            if not any(removed.isdisjoint(active | sites) for removed in past[ell]):
                continue
            ordered = [a for a in order(axes, ell) if a in active]
            columns = tuple(sum(1 << h for h, p in enumerate(shell) if p in exits[j])
                            for j in ordered)
            z = prefix(columns)
            masks = [0]*5
            loc = {}
            for j in active:
                a = arms.index(j)
                for b, d in enumerate(symbols(advance(axes, ell, a))):
                    if add(j, d) in sites:
                        loc[j, add(j, d)] = b
                        masks[a] |= 1 << b
                assert masks[a].bit_count() == len(exits[j])
            i = k = m = u = -1
            tag = total-7
            for arm in active:
                if arm == axes[0] or len(exits[arm]) != 1:
                    continue
                x, = exits[arm]
                if len(contacts[x]) < 2:
                    continue
                assert i == -1
                other, = contacts[x]-{arm}
                i, k, tag = arms.index(arm), arms.index(other), 1
                early, late = ordered.index(arm), ordered.index(other)
                for between in ordered[early+1:late]:
                    if any(contacts[p].isdisjoint(ordered[late:]) for p in exits[between]):
                        assert m == -1
                        m, tag = arms.index(between), 0
                        corner, = exits[between] & exits[other]
                        u = loc[between, corner]
            key = (ell, hole, *masks)
            assert key not in expected
            expected[key] = (tag, i, k, m, u, z, ordered)

assert len(expected) == 698
checked = Counter()
for row in Path(sys.argv[1]).read_text().splitlines():
    values = tuple(map(int, row.split()))
    assert len(values) == 17
    t, i, k, m, u, z, ordered = expected.pop(values[1:8])
    assert (values[0], *values[8:11], values[16]) == (t, i, k, m, u)
    low = (195, 195, 183, 162)[t]
    assert exp_bounds(low)[1] <= Fraction(z[0], z[4])
    for n, a in enumerate(ordered):
        h = values[11+arms.index(a)]
        assert exp_bounds(h)[0] >= Fraction(z[n+1], z[n]-z[n+1])
    checked[t] += 1
assert not expected and checked == {0: 34, 1: 332, 2: 316, 3: 16}
print("698 forward contact masks, 2792 arm bounds and 698 source bounds PASS")
