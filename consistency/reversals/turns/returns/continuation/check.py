"""Independent flag and scalar checks, plus an optional scan of the five-site heights."""
from collections import deque
from fractions import Fraction as Q
from hashlib import sha256
from math import factorial
from pathlib import Path
from struct import Struct
import sys

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def corners(i, j, choices):
    """Return the shared-corner mask twice, by distance and by direction."""
    if not (i and j and len(choices) == 4):
        return 0, 0
    axes = ((1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
    sign = -1 if 32262998 >> (5*i+j) & 1 else 1
    last = tuple(sign*a for a in axes[3 if j <= 2 else 1])
    step = axes[j]
    siblings = {axes[h] for h in choices if h != j}
    frame = (step, axes[0], last)
    distance = direction = 0
    for k, symbol in enumerate(axes):
        v = tuple(sum(a*b for a, b in zip(symbol, col)) for col in zip(*frame))
        x = tuple(a+b for a, b in zip(step, v))
        if any(sum(abs(a-b) for a, b in zip(x, y)) == 1 for y in siblings):
            distance |= 1 << k
        if v in siblings:
            direction |= 1 << k
    assert distance == direction and distance in (26, 24, 18, 10)
    return distance, direction


def blocks():
    # State = incoming symbol, in second half of a block, ordinary flag, physical
    # pending mask, previous edge was the second half of a block.
    seen = {(i, False, 0, 0, False) for i in range(5)}
    todo = deque(sorted(seen))
    edges = charged = missed = 0
    while todo:
        i, second, ordinary, pending, ended = todo.popleft()
        assert ordinary == (0 if ended else pending)
        assert not second or (not ordinary and not pending)
        for y in range(1, 32):
            choices = [k for k in range(5) if y >> k & 1]
            d = len(choices)
            arm = i != 0 and (d <= 2 or (d == 3 and
                  (i != 1 or 0 not in choices) and (i != 3 or 3 not in choices)))
            for j in choices:
                physical, flag = corners(i, j, choices)
                # Overapproximate actual shell tests by allowing either answer.
                for exempt in ((False, True) if i and d == 4 else (False,)):
                    edges += 1
                    paired = second or exempt
                    completed = arm and bool(pending >> j & 1)
                    penalty = not paired and arm and bool(ordinary >> j & 1)
                    nxt = (j, exempt and not second, 0 if paired else flag,
                           0 if exempt else physical, second)
                    assert not penalty or completed
                    if completed:
                        assert not paired and nxt == (j, False, 0, 0, False)
                        assert penalty != ended
                        charged += penalty
                        missed += not penalty
                    if nxt not in seen:
                        seen.add(nxt)
                        todo.append(nxt)
    assert charged > 0 and missed > 0
    print(f"Block records: {len(seen)} states, {edges} transitions, "
          f"{charged} charged and {missed} missed completions")


def constants():
    q = Q(99929867, 10**8)
    assert Q(997, 1000)*Q(1251, 1250)**2 < q*q
    assert 40*q**5258 < 1
    assert 58**2 > 33*100
    for C, floor, tail, cases in [
        (510000000, Q(3, 10**6), Q(1, 3000),
         [(12, 9100, 9160000, 10**11, 300),
          (15, 9920, 9930000, 10**12, 4000),
          (16, 9972, 9976000, 10**13, 12500)]),
        (530000, Q(287, 100000), Q(344, 10**9),
         [(12, 9100, 9144171, 120000000, 208),
          (15, 9920, 9923537, 1500000000, 2753),
          (16, 9972, 9973208, 4400000000, 8277)])
    ]:
        assert 40*Q(65, 100)*58 < C*floor
        assert C*q**40001 < tail
        for m, r, rho, b, a in cases:
            assert Q(r, 10000) + tail + Q(C, b) < Q(rho, 10**7)
            assert b*rho**a < (10**7)**a
            print(f"C={C} m={m} fraction >1/{a}, frequency >1/{5258*a}")


def heights(walk, table):
    raw = Path(walk).read_bytes()
    assert sha256(raw).hexdigest() == "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6"
    lines = raw.splitlines()
    assert int(lines[0]) == len(lines)-1 == 359225
    rows = []
    for line in lines[1:]:
        i, d, *children = map(int, line.split())
        assert 0 <= i <= 4 and len(children) == d <= 5
        assert all(0 <= j < 359225 for j in children)
        rows.append(children)
    B = 10**8
    upper = 67788000
    assert sum(Q(upper, B)**k / factorial(k) for k in range(9)) > Q(65, 33)
    lower = {}
    for d in range(1, 6):
        z = Q(33, 65 * 2**(d-1))
        lower[d] = int(B*(z - z*z/2))
    record = Struct("<71i1136x")  # Flag zero, then skip the other four flags.
    digest = sha256()
    count = 0
    worst = (10**30,)
    with open(table, "rb") as stream:
        for v, children in enumerate(rows):
            buf = stream.read(record.size)
            assert len(buf) == record.size
            digest.update(buf)
            if not any(rows[j] for j in children):
                continue
            count += 1
            lo = lower[len(children)]
            D = record.unpack(buf)
            assert D[18] <= 65000000
            # Each line is smallest at the indicated endpoint.
            for k, c in enumerate(D):
                u = 16*c + (k-18)*(upper if k < 18 else lo)
                if u < worst[0]:
                    worst = (u, v, k)
        assert stream.read(1) == b""
    assert digest.hexdigest() == "acbca93f75a9c515791508f67ad6404425672b86b21362f632e630b8d6c331d8"
    assert count > 0 and worst[0] > 16*287000
    print(f"Rows admitting two steps: {count}. Minimum {worst[0]}/{16*B} "
          f"at row {worst[1]}, line {worst[2]} (zero-based)")


if __name__ == "__main__":
    if len(sys.argv) not in (1, 3):
        raise SystemExit("usage: python3 -IB check.py [walk.txt five.bin]")
    blocks()
    constants()
    if len(sys.argv) == 3:
        heights(*sys.argv[1:])
    else:
        print("Height scan skipped. The improved frequencies require the scan.")
