from pathlib import Path
from fractions import Fraction as F
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
rows = Path(sys.argv[1]).read_text().splitlines()
assert len(rows) == 14
lower = []
for n, line in enumerate(rows, 1):
    step, pcut, p, field, value, _, _ = line.split()
    assert int(step) == n and (pcut, p, field) == ("pcut", "14/64", "d")
    assert int(value.split("/")[1]) == 2**30
    lower.append(F(value))
assert min(lower) > F(1127, 1000)
print("full half-edge prefix, n = 1..14, smallest D_n lower bound", min(lower))
