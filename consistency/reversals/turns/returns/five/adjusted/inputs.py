"""Small-denominator check for all rounded ratios in returns.cpp."""
from struct import unpack
import sys

if not __debug__:
    raise ArithmeticError("enable assertions")

B = 2**24
with open(sys.argv[1]) as graph, open(sys.argv[2], "rb") as table:
    n = int(graph.readline())
    assert n == 359225
    small = []
    degrees = []
    for i in range(n):
        symbol, degree, *dest = map(int, graph.readline().split())
        assert len(dest) == degree
        degrees.append(degree)
        a = unpack("=48i", table.read(192))
        if min(a[::16]) < 10**6:
            small.append(dest)
    assert len(small) == 6
    assert all(degrees[v] == 0 for dest in small for v in dest)
    assert not table.read(1)
# With slope 0 those six rows have zero return at every horizon.
# All other ratios have denominator at least floor(0.03 B).
assert (15*B + 15*B)*10**6 < (3*B//100)*(2**31-1)
print("6 low constant rows, none with a two-edge continuation")
