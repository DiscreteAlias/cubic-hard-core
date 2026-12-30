"""Lower bound the distance from every listed arrival to every listed source."""
from collections import defaultdict
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "feasibility"))
from ordinary import O, Region, arcs, cases, configure, root, states, steps

if not __debug__:
    raise RuntimeError("assertions required")

unit = 10**8
masks = (1, 2, 4, 8, 16, 3, 6, 9, 10, 12, 17, 18, 20, 24)


def star(r, nb, vac):
    den = r.count(vac)[0]
    assert den > 0
    moments = []
    for mask in masks:
        bits = [j for j in range(5) if mask & (1 << j)]
        if all(j in nb for j in bits):
            num = r.count(vac, {nb[j] for j in bits})[0]
            assert 0 <= 2*num <= den
            moments.append(unit*num//den)
        else:
            moments.append(0)
    return tuple(moments)


def verify():
    sources = defaultdict(list)
    arrivals = []
    for name, rule in cases:
        configure(rule)
        for line in (root / (name + ".txt")).read_text().splitlines():
            r = Region(list(map(int, line.split())))
            row = arcs[r.s]
            key = (states[r.s][0], len(row))
            sources[key].append(star(r, {i: steps[i] for i in row}, set()))
            vac = {O}
            for i, j in row.items():
                assert states[j][0] == i and set(r.second[i]) == set(arcs[j])
                arrivals.append(((i, len(arcs[j])), star(r, r.second[i], vac)))
                vac.add(steps[i])
    assert sum(map(len, sources.values())) == 795 and len(arrivals) == 3596

    count = 0
    least = single = unit
    for key, arrival in arrivals:
        for source in sources[key]:
            count += 1
            gaps = [abs(x-y) for x, y in zip(source, arrival)]
            least = min(least, max(gaps))
            single = min(single, max(gaps[:5]))
    print("Compatible pairs", count, "minimum floor gaps", least, single)
    assert least == 2497067 and single == 459906
    print("Two-edge test PASS")


if __name__ == "__main__":
    verify()
