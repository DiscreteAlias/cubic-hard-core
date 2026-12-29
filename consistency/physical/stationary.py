"""Integer implications of the degree and displacement upper bounds at activity one."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions")

caps = [F(n, 10**7) for n in (0, 1715730, 2117852, 2299808, 2403682, 2470880)]
for d, c in enumerate(caps[1:], 1):
    assert (d-c)**(d+1) <= c*(d+1)**(d+1)
A = max(d*c for d, c in enumerate(caps[:5]))
B = 5*caps[5]
assert A == F(".9614728") < 1 < F("1.23544") == B
assert A**844 * B**156 < 1
print("Five-child frequency > 156/1000")

z, q = F(4, 5), F(924, 1000)
assert q**1000 < z**354
assert 1 - 2*F(354, 1000) == F(292, 1000)
print("Manhattan norm of mean step < 292/1000")
