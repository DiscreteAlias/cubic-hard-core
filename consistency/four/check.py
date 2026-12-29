"""Test physical histories and dyadic bounds. The large replay supplies actual choices."""
from pathlib import Path
from fractions import Fraction as F
import re
import sys

if not __debug__:
    raise RuntimeError("Checks require assertions")

def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def walk(word):
    r = (0, 0, 0)
    gone = {(-1, 0, 0), (-2, 0, 0)}
    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    prev = 0
    out = [r]
    for a in map(int, word):
        order = ("05342", "03542", "30542", "04352", "04532")[prev]
        dirs = [tuple(s*i for i in axis) for axis in basis for s in (1, -1)]
        d = [0, 2, 3, 4, 5][a]
        gone.add(r)
        gone.update(add(r, dirs[int(t)]) for t in order[:order.index(str(d))])
        r = add(r, dirs[d])
        assert r not in gone
        if a:
            basis = (dirs[d], dirs[0], dirs[6-2*(d//2)+((32262998 >> (5*prev+a)) & 1)])
        prev = a
        out.append(r)
    return out


def pieces(text):
    parts = text.split("fourth shell rule ")
    assert len(parts) == 5
    assert text.count("third shell 4363196 / 392562542") == 1
    assert text.count("third shell 6166340 / 392562542") == 1
    return parts[1:]


root = Path(__file__).resolve().parent
logs = sys.argv[1:] or [root / "depth.log", root / "routes.log"]
assert len(logs) == 2
depth, route = (pieces(Path(f).read_text()) for f in logs)
S = 1 << 48
total = 0
for i, (x, y) in enumerate(zip(depth, route, strict=True)):
    assert x.splitlines()[0] == y.splitlines()[0]
    assert x.startswith(f"{1+i%2} omissions {[3453911, 2532969, 6152911, 4907213][i]} / 678217574 ")
    for w in ["332043", "334303"] + ["00000010"+s for s in ("2340", "4241", "2430", "3241")]:
        assert f"\n{w} kept\n" in y
        walk(w)
    assert "straight ray repeats after 6 distinct states" in y
    assert [int(c) for c in re.findall(r"prefix length \d+ mixed pairs (\d+)", y)] == [0, 0, 0, [44, 36, 59, 51][i]]
    m = re.search(r"length 3 prefix (\d+) split (\S+) target (\S+) keep (\d+) omit (\d+)", y)
    w, start, end, yes, no = m.groups()
    a, b = (tuple(map(int, u.split(","))) for u in (start, end))
    assert len(w) == 3 and yes[:3] == no[:3] == w and yes[3] != no[3]
    for word in [yes, no]:
        pts = walk(word)
        assert pts[3] == a and pts[-1] == b
        assert [sum(abs(q-z) for q, z in zip(u, b)) for u in pts[3:]] == [5, 4, 3, 2, 1, 0]
    rows = re.findall(r"depth (\d+) edges (\d+) checks (\d+) odds (\d+) (\d+) gap", x)
    assert len(rows) == 6
    for j, row in enumerate(rows, 8):
        n, edges, checks, lo, hi = map(int, row)
        assert n == j and checks == 88*edges and 0 <= lo < hi <= S
        gap = F(hi, S+hi) - F(lo, S+lo)
        assert gap > F(28687, 100000)
    total += edges
    print(["A1", "A2", "B1", "B2"][i], yes, no, "depth 13 gap >=", gap)
assert total == 1559835346
print("depth 13 edges", total, "equalities", 88*total)
