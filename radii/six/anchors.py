"""Compute anchor records for the residual third-shell profiles."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from pathlib import Path
import os
import subprocess
import sys

from verify import S, shape
from tilt import strengthened

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

GROUP = list(product(permutations(range(3)), product((-1, 1), repeat=3)))


def act(g, x):
    return tuple(x[i]*s for i, s in zip(*g))


def canonical(holes):
    return min(tuple(sorted(act(g, x) for x in holes)) for g in GROUP)


def orbits(holes):
    """Map each common image of a fourth-shell test and its holes to its sites."""
    result = {}
    for k in S[4]:
        rep = tuple(sorted(map(abs, k), reverse=True))
        image = min(tuple(sorted(act(g, x) for x in holes))
                    for g in GROUP if act(g, k) == rep)
        result.setdefault((rep, image), []).append(k)
    return result


def build():
    # The labels identify the same anchors in all arithmetic tables.
    a, b, c = (3, 0, 0), (2, 1, 0), (1, 1, 1)
    patterns = {3: (a,), 4: (b,), 5: (c,)}
    for n in range(1, 4):
        patterns[5+n] = (c, (-1,)*n+(1,)*(3-n))
    tips = [(0, 0, 3), (0, 0, -3), (0, 3, 0), (0, -3, 0), a, (-3, 0, 0)]
    seen = {canonical(x) for x in patterns.values()}
    i = 11
    groups = [combinations(tips, n) for n in range(2, 7)]
    for kind in (210, 111):
        groups.append([(b, x) for x in S[3] if shape(x) == kind and x != b])
    for group in groups:
        for holes in group:
            code = canonical(holes)
            if code not in seen:
                seen.add(code)
                patterns[i] = holes
                i += 1
    assert i == 35 and len(seen) == len(patterns)
    return patterns


PATTERNS = build()


def encode(i):
    X = PATTERNS[i]
    groups = orbits(X)
    rows = [(i, len(X), len(groups)), *X]
    for k, image in groups:
        rows.extend([k, *image])
    return "".join(" ".join(map(str, row))+"\n" for row in rows)


def regenerate(exe):
    def compute(i):
        return subprocess.check_output([exe], input=encode(i), text=True)
    with ThreadPoolExecutor(max_workers=int(os.getenv("RADIUS_THREADS", 3))) as pool:
        for data in pool.map(compute, PATTERNS):
            print(data, end="", flush=True)


def load_records(file):
    data = defaultdict(list)
    for line in file.read_text().splitlines():
        i, tag, a, b = line.split()
        data[int(i)].append((tag, a, b))
    assert set(data) == set(PATTERNS)
    records = {}
    for i, X in PATTERNS.items():
        groups = orbits(X)
        rows = data[i]
        assert len(rows) == 1+len(groups) and rows[0][0] == "C"
        n, z = map(int, rows[0][1:])
        assert 0 < n < z
        cost = {}
        for t, (sites, line) in enumerate(zip(groups.values(), rows[1:], strict=True)):
            tag, index, frac = line
            assert tag == "L" and int(index) == t
            assert 0 <= Q(frac) <= 1
            for k in sites:
                cost[k] = Q(n, z)*Q(frac)
        assert set(cost) == set(S[4])
        records[i] = (X, Q(n, z), cost, z)
    return records


def export(directory):
    source = {}
    for line in (directory / "baseline.txt").read_text().splitlines():
        m, j, w = map(int, line.split())
        assert (m, j) not in source and 0 <= m < 64 and 0 <= j < 38
        source[m, j] = w
    # A competing p4 must exceed .397 since p5 is at least p3(full).
    assert Q(397, 1000)-Q(801430887759, 25149948757534) < Q(365326397, 10**9)
    records = load_records(directory / "anchor_counts.txt")
    print(len(records))
    for i, (X, z, cost, Z) in records.items():
        mask = sum(1 << S[3].index(v) for v in X)
        print(i, mask, int(z*10**9), Z, *(int(cost[k]*10**9)+1 for k in S[4]))
    rows = [list(map(int, line.split()))
            for line in (directory / "remaining.txt").read_text().splitlines()]
    gains = strengthened(source, [row[:3] for row in rows])
    for row, coeff in zip(rows, gains, strict=True):
        print(*row, *coeff)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        export(Path(__file__).resolve().parent)
    elif len(sys.argv) == 2:
        regenerate(sys.argv[1])
    else:
        raise SystemExit("Usage: python3 anchors.py [compiled_counter]")
