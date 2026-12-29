"""Verify the numerical hypotheses for the finite response corollary."""
from pathlib import Path
from fractions import Fraction as F
import re
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
path = Path(sys.argv[1]) if sys.argv[1:] else Path(__file__).with_name("audit.log")
text = path.read_text()
S = 10**14
assert "Complete labelled masks 58227567, directed edges 209920789\n" in text
assert "Walk edges checked 209920789, overlap equalities 7976989982\n" in text
m = re.search(r"Exact comparison pairs 58227567, with L < U \d+, least scaled slack rounded down (\d+)", text)
margin = int(m.group(1))
assert margin >= 24867
m = re.search(r"Root L=(\d+)/(\d+) U=(\d+)/(\d+) gap=(\d+)/(\d+)", text)
l, a, u, b, g, c = map(int, m.groups())
assert a == b == c == S and 0 <= l < u <= S//2 and g == u-l >= 6600020000000
m = re.search(r"Extra steps (\d+), uncovered 0, least margin (\d+)\nUnpinned continuations verified to height at most (\d+)", text)
steps, gap, height = map(int, m.groups())
assert steps <= height <= 9 and gap >= 20000
d, r = F(1, 4100000000), F(1, 2250)
assert d < F(margin, S+margin) and d/2 > 4*r**3/3
assert 2*r*r == F(1, 2531250)


def bounds(q):
    z = (q-1)/(q+1)
    assert 0 < z < 1
    lower = 2*(z+z**3/3)
    return lower, lower+2*z**5/(5*(1-z*z))


w = bounds(F(S-l, S-u))[0]
B = bounds(F(64, 33))[1]
assert w > F(869, 10000) and B < F(663, 1000)
assert w/B*F(33, 64)**2 > F(348, 10000)
assert w/20*F(33, 64) > F(224, 100000)
print("Raw margin, unpinned height and exponential constants checked")
