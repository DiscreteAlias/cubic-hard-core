"""Certify the complete-turn caps using rational supporting planes."""

from fractions import Fraction as F
from math import prod


GAMMA = F(11153, 10000)
MILLION = 10**6
CAP = (
    (31250,),
    (171573, 191356),
    (211786, 224487, 236204),
    (229981, 239541, 248389, 256498),
    (240369,),
    (247088,),
)


def separate():
    assert F(CAP[0][0], MILLION) == F(1, 32)
    for d in range(1, 6):
        for r, cap in enumerate(CAP[d]):
            m = F(cap, MILLION)
            c = d - r + r * GAMMA
            assert (c - m) ** (d + 1) < (d + 1) ** (d + 1) * m * GAMMA**r
    ranked = []
    for n in (0, 2, 3):
        values = sorted(
            (cap for row in CAP for r, cap in enumerate(row) if r <= n),
            reverse=True,
        )
        ranked.append(values[0])
        assert values[0] - values[1] >= 1301
    straight, side, middle = ranked
    assert ranked == [247088, 248389, 256498]
    assert 4 * side == 993556
    assert straight + 2 * side + middle - 1301 == 999063
    small = max(row[0] for row in CAP[:4])
    assert 3 * straight + small == 971245
    print("Separate caps verified, largest nonexceptional total 999063")


def plane(marked, adjustment, mu, cap, point):
    """Positive adjustment counts early corners, negative gives the late position."""
    m = F(cap, MILLION)
    v = [F(x, 10**8) for x in point]
    assert len(v) == 3 and all(F(1, 2) <= x <= 1 for x in v)
    c = [GAMMA if i < marked else F(1) for i in range(3)]
    if adjustment > 0:
        full = m + adjustment * mu
        terms = []
        for j in range(adjustment):
            c[j] -= mu
            terms.append((-mu, tuple(i for i in range(3) if i != j)))
    elif adjustment == -1:
        full = m - mu
        terms = [(mu, (1, 2))]
    else:
        assert adjustment == -2
        full = m - mu / 2
        terms = [(-mu / 2, (0, 1)), (mu, (1,))]

    # At most two factors in each proper reciprocal monomial.
    assert full > 3 * sum(-a for a, indices in terms if a < 0)
    terms.append((full, (0, 1, 2)))
    value = m - sum(ci * (1 - vi) for ci, vi in zip(c, v))
    gradient = c.copy()
    for a, indices in terms:
        term = a / prod(v[i] for i in indices)
        value += term
        for i in indices:
            gradient[i] -= term / v[i]
    lower = value + sum(
        g * ((F(1, 2) if g > 0 else 1) - vi)
        for g, vi in zip(gradient, v)
    )
    assert lower > 0
    return int(lower * 10**9)


def pair(early_marks, count, position, multiplier, early, late, expected):
    mu = F(multiplier, 10000)
    a = plane(early_marks, count, mu, *early)
    b = plane(5 - early_marks, -position, mu, *late)
    total = early[0] + count * late[0] + 247088 + (2 - count) * 248389
    assert total == expected <= 999982
    print(f"Total {total}, lower bounds in billionths {a} and {b}")


def returns():
    high = 5 * F(CAP[5][0], MILLION)
    low = 3 * F(CAP[5][0], MILLION)
    assert 4 * F(CAP[5][0], MILLION) == F(988352, MILLION)
    assert high**7 * low**5 < 1
    assert high**2 < (GAMMA * F(9878, 10000) ** 2) ** 5
    assert F(11, 10) < GAMMA * F(99312, 100000) ** 2
    print("Degree factor below 0.9878, threshold factor below 0.99312")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    separate()
    # The two rows needed for the proof with all shared turns marked.
    pair(3, 2, 2, 143, (247960, (71049274, 71049274, 67463348)),
         (252467, (65440760, 67344647, 74608467)), 999982)
    pair(2, 1, 2, 200, (242129, (70607696, 65605931, 73170294)),
         (262113, (67366656, 69930956, 69269897)), 999719)
    # Also check both first-position rows of the original table.
    pair(2, 1, 1, 329, (238504, (73222597, 64754992, 72221242)),
         (264703, (64621442, 70548377, 70548377)), 998684)
    pair(3, 1, 1, 193, (250921, (73012528, 68007511, 68007511)),
         (253393, (64187950, 67584796, 75377323)), 999791)
    returns()
