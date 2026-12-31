"""Combine certified bounds only when the initial and terminal heights agree."""
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise ArithmeticError("enable assertions")
here = Path(__file__).resolve().parent


def check(name, e, f, n, d, expected):
    lines = (here/(name+".log")).read_text().splitlines()
    assert lines[:3] == [
        f"early {e} late {f} in ten-thousandths",
        "horizon 8, eta 9738, grid 2048, mark 1404 through 4179",
        f"slopes {16*d}",
    ]
    for m, line in enumerate(lines[3:11], 1):
        assert line.startswith(f"depth {m} peak ") and 0 < int(line.split()[-1]) <= 14*2**24
    words = lines[11].split()
    assert words[1] == "fresh/h" and words[5] == "after/g"
    fresh, after = int(words[2]), int(words[6])
    if n != 10000:
        assert lines[12] == f"normalizer {n} in ten-thousandths"
    bound = max(F(fresh, 1978519), F(after, 10**6))*F(n, 10000)
    assert lines[-1] == f"upper millionths {expected}"
    assert 0 < bound <= F(expected, 10**6)
    return F(expected, 10**6)


third = check("third", 10000, 3334, 9900, 1, 989927)
half = check("half", 10000, 5000, 10000, 4, 997482)
check("eight", 0, 10000, 10000, 4, 650862)
full = check("full", 10000, 10000, 10000, 4, 1031466)
assert "millionths fresh/h 1441747 " in (here/"full.log").read_text()
assert F(1441747, 1978519) < F("0.728701")
v = F("0.074")
assert (1-v)/2+v == F("0.537")
assert (1-v)*half+v*full == F("0.999996816") < 1
w = F(2535, 16660)
assert (1-w)*F("0.3334")+w/2 == F("0.35875")
assert (1-w)*third+w*half < F("0.991076576") < F("0.991077")
assert F("0.9738")+F("0.017277") == F("0.991077")
assert F("3.5")/2*F(2, 10**9)*F("125.125")*2**24/F("0.94") < 8
print("common-height comparison passed for 0.35875 at 0.991077 and 0.537 at 0.999996816")
