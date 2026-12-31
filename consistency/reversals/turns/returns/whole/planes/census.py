"""Optional census for the original six-site event using six witness words."""

from collections import Counter
from operator import add


ORDER = ((0, 4, 2, 3, 1), (0, 2, 4, 3, 1), (2, 0, 4, 3, 1),
         (0, 3, 2, 4, 1), (0, 3, 4, 2, 1))
UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
CAP = (
    (31250,), (171573, 191356), (211786, 224487, 236204),
    (229981, 239541, 248389, 256498), (240369,), (247088,),
)


def plus(a, b):
    return tuple(map(add, a, b))


def neg(a):
    return tuple(-x for x in a)


def directions(frame):
    x, y, z = frame
    return x, y, neg(y), z, neg(z)


def move(frame, i, j):
    if j == 0:
        return frame
    x, y, z = frame
    t = z if j <= 2 else y
    return directions(frame)[j], x, neg(t) if 32262998 >> (5*i + j) & 1 else t


def witness(word):
    frame = UNIT
    site = (0, 0, 0)
    dead = set()
    previous = 0
    for step in map(int, word):
        assert site not in dead
        dead.update([site, plus(site, neg(frame[0]))])
        order = ORDER[previous]
        for j in order[:order.index(step)]:
            dead.add(plus(site, directions(frame)[j]))
        frame = move(frame, previous, step)
        previous = step
        site = plus(site, frame[0])
    assert site not in dead
    return {tuple(sum(x * (z - y) for x, y, z in zip(t, site, p)) for t in frame)
            for p in dead}


def catalog(last, hole):
    e = directions(UNIT)
    routes = {}
    incidence = Counter()
    for j in ORDER[last]:
        if j == hole:
            continue
        basis = directions(move(UNIT, last, j))
        routes[j] = [plus(e[j], basis[k]) for k in ORDER[j]]
        incidence.update(routes[j])
    visible = set(incidence)
    back = {i: plus(neg(e[0]), e[i]) for i in range(1, 5)}
    holes = {1: (1, 2, 3, 4), 2: (1, 2, 3), 3: (1, 2), 4: (1, 2)}
    words = {1: '00001', 2: '00002', 3: '00033', 4: '00004'}
    tests = [(words[last], {back[k] for k in holes[last]})]
    if last == hole == 2:
        tests = [('00022', {plus(e[0], e[2])}), ('02212', {back[1]})]
    maximal = []
    for word, excluded in tests:
        dead = witness(word)
        assert all(e[j] not in dead for j in routes)
        assert visible - dead == visible - excluded
        maximal.append(visible - excluded)
    bits = {site: 1 << i for i, site in enumerate(sorted(visible))}
    shared = sum(bits[site] for site in visible if incidence[site] == 2)
    tables = []
    for j, menu in routes.items():
        exits = [bits[p] for p in menu]
        avoid = exits[ORDER[j].index(0 if j == 1 else 3)] if j in (1, 3) else 0
        rows = {}
        for chosen in subsets(sum(exits)):
            d = chosen.bit_count()
            eligible = j and (d < 3 or d == 3 and not chosen & avoid)
            marks = (chosen & shared).bit_count() if eligible else 0
            rows[chosen] = ((d, marks), tuple(b for b in exits if b & chosen))
        tables.append((sum(exits), rows))
    masks = [sum(bits[p] for p in sites) for sites in maximal]
    return tables, shared, masks


def subsets(mask):
    child = mask
    while child:
        yield child
        child = (child - 1) & mask
    yield 0


def classify(rows, shared):
    triple = next(j for j, (t, exits) in enumerate(rows) if t[1] == 3)
    sides = [j for j, (t, exits) in enumerate(rows) if t[1] == 2]
    for j in sides:
        first, last = sorted((triple, j))
        if rows[last][1][0] in rows[first][1]:
            return rows[first][0][1], rows[last][0][1], 1
    for j in sides:
        assert j > triple and rows[j][1][1] in rows[triple][1]
        assert not rows[j][1][0] & shared
    return 3, 2, 2


def check():
    considered = maxima = 0
    marked = Counter()
    cases = Counter()
    for last in range(1, 5):
        for hole in range(5):
            tables, shared, masks = catalog(last, hole)
            maxima += len(masks)
            seen = set()
            for mask in masks:
                for shell in subsets(mask):
                    if shell in seen:
                        continue
                    seen.add(shell)
                    considered += 1
                    n = shell.bit_count()
                    if n < 6 or n + (shell & shared).bit_count() < 9:
                        continue
                    rows = [table[m & shell] for m, table in tables]
                    if not any(t[1] for t, exits in rows):
                        continue
                    types = tuple(sorted(t for t, exits in rows))
                    marked[types] += 1
                    if sum(CAP[d][r] for d, r in types) > 999063:
                        assert types == ((3, 2), (3, 2), (3, 3), (5, 0))
                        cases[classify(rows, shared)] += 1
    totals = maxima, considered, marked.total(), len(marked)
    assert totals == (21, 204800, 114969, 547)
    assert cases == {(2, 3, 1): 20, (3, 2, 1): 2, (3, 2, 2): 3}
    print("Maximal masks, masks, marked masks, lists", *totals)
    for key in sorted(cases):
        print("Early marks, late marks, corners", *key, "masks", cases[key])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
