"""Produce rational lower chords for U=1+exp(s) and V=U log(1+exp(-s))."""
from fractions import Fraction as F
from math import ceil, floor

D, C = 2**30, 10**6


def node(j, M):
    x = F(j, M)
    term = lo = F(1)
    for k in range(1, 41):
        term *= x/k
        lo += term
    hi = lo + term*x/41/(1-x/42)
    # T = 2 atanh(1/(1+2 exp(s))). All omitted terms are nonnegative.
    y = F(floor(2**60/(1+2*hi)), 2**60)
    t = 2*sum(y**k/k for k in range(1, 32, 2))
    return lo+1, hi+1, (lo+1)*t


for level in range(6):
    M = 32 << level
    u, _, v = node(0, M)
    for j in range(1, 7*M//2+1):
        w, W, z = node(j, M)
        # On this cell U'' <= W-1 and V'' <= P/2 <= 1/(2u).
        du, dv = (W-1)/(8*M*M), 1/(16*u*M*M)
        print(floor(C/W), ceil(C/u), floor(D*(u-du)), floor(D*(v-dv)),
              floor(D*(w-du)), floor(D*(z-dv)))
        u, v = w, z
