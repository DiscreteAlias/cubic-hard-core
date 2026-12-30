"""The remaining small shells and the nine-path slice at unit activity."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise ArithmeticError("enable assertions")
g = run_path(str(Path(__file__).resolve().parents[1] / "geometry" / "verify.py"))
neighbors, dirs, advance, add = (
    g[k] for k in ("neighbors", "directions", "advance", "add"))
g["classify"]()
groups, masks = Counter(), Counter()
for ell, hole in product(range(1, 5), range(5)):
    arms = [i for i in range(5) if i != hole]
    seen = set()
    shared = {j: g["TOUCH"][j] & g["bits"](set().union(*(
        neighbors(g["D"][k]) for k in arms if k != j))) for j in arms}
    block = {j: 0 for j in arms}
    for j, b in ((1, 0), (3, 3)):
        if j != hole:
            xy = dirs(advance(g["FRAME"], ell, j))[b]
            block[j] = g["bits"]({add(g["D"][j], xy)})
    for top in g["claimed"](ell, hole):
        subset = top
        while subset:
            s = subset
            subset = (s-1) & top
            n = s.bit_count()
            if n < 5 or n > 9 or s in seen:
                continue
            seen.add(s)
            d = {j: (g["TOUCH"][j] & s).bit_count() for j in arms}
            total = sum(d.values())
            if total < 9 or (n > 6 and total != 9):
                continue
            turns = [j for j in arms if j and s & shared[j] and
                     (d[j] < 3 or (d[j] == 3 and not (s & block[j])))]
            single = [j for j in turns if d[j] == 1]
            groups[n, total, 0] += 1
            groups[n, total, 1] += bool(turns)
            groups[n, total, 2] += bool(single)
            groups[n, total, 3] += len(single)
            masks[n, total, 1] += sum((s & shared[j]).bit_count() for j in turns)
expected = {
    (5, 9): (682, 682, 366, 366, 3418),
    (5, 10): (16, 16, 0, 0, 100),
    (6, 9): (11110, 11043, 5343, 5983, 38742),
    (6, 10): (2459, 2459, 870, 870, 11102),
    (6, 11): (129, 129, 0, 0, 719),
    (7, 9): (15526, 15321, 4547, 4652, 34922),
    (8, 9): (2441, 2101, 201, 201, 2735),
    (9, 9): (27, 0, 0, 0, 0),
}
assert {(a, b) for a, b, t in groups} == set(expected)
print("sites paths sources eligible single_sources single_choices pairs")
for n, total in sorted(expected):
    values = (*(groups[n, total, t] for t in range(4)), masks[n, total, 1])
    assert values == expected[n, total]
    print(n, total, *values)
assert sum(groups[n, 9, 1] for n in range(6, 10)) == 28465
assert sum(masks[n, 9, 1] for n in range(6, 10)) == 76399
