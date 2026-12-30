"""Scalar parts of the five-site pressure test in mesh units."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise ArithmeticError("enable assertions")

catalog = run_path(str(Path(__file__).with_name("contacts.py")))
catalog["geo"]["classify"]()
# Arm slope before the multiplier, support slope and source slope.
B, d = 10**8, F(1, 200)
b, alpha, parent = F(13, 4), F(37, 16), F(13, 4)
factor = B*d**2/32
assert (2*b+alpha)*factor < 750
assert (3*b+alpha)*factor < 960
assert (2*alpha+parent)*factor < 700
assert F(30768, 10**6) >= 6*d
assert 4*F(693148, 10**6) < 555*d
Q, rho, c = F(99929867, B), F(997, 1000), F(1251, 1250)
assert rho*c**2 < Q**2 and Q**5258*40 < 1
assert rho*F(1560000, B) > (rho-F(974, 1000))*F(13, 20)
print("Interpolation reserves 750, 960, 700 and rates 997/1000, 974/1000 PASS")
