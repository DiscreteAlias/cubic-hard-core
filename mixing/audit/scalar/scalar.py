#!/usr/bin/env python3
"""Independent scalar implications of a successful positive-band chord pass.

Run python3 -B scalar.py. Only Python's standard library is needed.
All bounds are rational. The proof checks remain enabled under python -O.
"""
from fractions import Fraction as F
from functools import lru_cache


def require(condition, *detail):
    if not condition:
        raise ArithmeticError(detail)


# For z = i / GRID, use (1+z/n)^n <= exp(z) <= (1-z/n)^(-n).
# Repeated squaring with a common denominator SCALE rounds outwards.
GRID = 10**8
SCALE = 10**32
BITS = 48
N = 1 << BITS
D = F(374, 100)
H = F(1, 1000)
MICRO = 10**6


def ceildiv(a, b):
    return -((-a) // b)


@lru_cache(None)
def exp_lower(i):
    require(0 <= i < N * GRID, i)
    v = SCALE + (SCALE * i) // (N * GRID)
    for _ in range(BITS):
        v = v * v // SCALE
    return v


def exp_upper(i):
    require(0 <= i < N * GRID, i)
    v = ceildiv(SCALE * N * GRID, N * GRID - i)
    for _ in range(BITS):
        v = ceildiv(v * v, SCALE)
    return v


def mesh(j):
    return j * (GRID // 1000)


def cap_sum(j, V):
    # Find Q>=0 with (e^x - 1)e^Q >= V using only lower bounds.
    factor = (exp_lower(mesh(j)) - SCALE) * V.denominator
    target = V.numerator * SCALE**2

    def works(i):
        return factor * exp_lower(i) >= target

    lo, hi = -1, 4 * GRID
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if works(mid):
            hi = mid
        else:
            lo = mid
    require(0 <= hi <= 4 * GRID and works(hi), j, V)
    return F(hi, GRID)


@lru_cache(None)
def cell(j):
    a = 1 - F(SCALE, exp_lower(mesh(j)))
    b = 1 - F(SCALE, exp_upper(mesh(j + 1)))
    require(F(29, 1000) < a < b < F(1, 2), j)
    return a, b


def proof(L, U, V, capped=False):
    require(0 < L <= U < V < 1)
    require(U * (1 + U)**5 > L * (1 + V)**5)
    lower_odds = U / (1 + V)**5
    require(V < U * (1 + lower_odds))
    first = 31 if capped else 30
    require((1 + lower_odds) * SCALE > exp_upper(mesh(first)))
    require((1 + U) * SCALE < exp_lower(mesh(683)))
    delta = (V - U) / U
    floor = F(9, 1000) if capped else F(6, 100)  # units of 10^-6
    margins = []
    for j in range(first, 683):
        x = j * H
        a, b = cell(j)
        Q = cap_sum(j, V)
        selected = (4 + (1 + H) * D) / a
        if capped:
            generic = max(F(21), 20 + D * (Q + 1 / a))
            T = F(45, 100)
            gain = 46 * (min(x, T) - b * min(Q, 5 * T))
        else:
            generic = 21 + D * (4 + 1 / a)
            gain = F(511, 10) * (x - b * Q) + F(315, 100) * (1 - 5 * b)
        C = (1 - a) * min(generic, selected)
        margin = (188 - C) / 8 - MICRO * D * b * delta + gain
        require(margin > floor, L, U, V, j, margin, floor)
        margins.append((margin, j))
    worst, j = min(margins)
    require(len(margins) == 683 - first)
    # Floor in integer units of 10^-15, including the conversion from micro.
    print(f"PASS cells={len(margins)} worst_j={j} "
          f"slack_floor_1e-15={int(worst * 10**9)}")


if __name__ == "__main__":
    for L, U, V, capped in (
        ("0.972", "0.97770048", "0.977722", False),
        ("0.97770048", "0.9782", "0.9782215", False),
        ("0.97770048", "0.9784", "0.9784215", False),
        ("0.97770048", "0.9784", "0.9784223", True),
    ):
        mode = "truncated" if capped else "affine"
        print(f"{mode} L={L} U={U} V={V}")
        proof(F(L), F(U), F(V), capped)
