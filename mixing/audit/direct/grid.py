#!/usr/bin/env python3
"""Derive signed interval bounds for the final band using only integer arithmetic.

The output is a C++ header for rows.cpp. No graph or certificate enters this file.
All decimals represent exact rationals. No Python assertions are needed.
"""

from functools import lru_cache
from itertools import product
import sys

S = 10**8                      # slopes, intercepts, activity
L, U = 97770048, 97840000      # activity numerators over S
M = 10**13                     # logarithms
R = 10**30                     # exponentials
T = 10**9                      # p and p*s
J = 1000
B = [17_000_000 * (k - 9) for k in range(32)]


def check(ok):
    if not ok:
        raise ValueError('bound not certified')


def ceil(n, d):
    return -((-n) // d)


@lru_cache(maxsize=2048)
def exp(x):
    """Bound R*exp(x/M) by outward rounding of every term."""
    check(-M <= x <= 4*M)
    if x < 0:
        lo, hi = exp(-x)
        return R*R // hi, ceil(R*R, lo)
    lo = hi = a = b = R
    for n in range(1, 39):
        a = a*x // (M*n)
        b = ceil(b*x, M*n)
        lo += a
        hi += b
    # Successive ratios after term 39 are <= 4/40.
    return lo, hi + 2*ceil(b*x, 39*M)


def log(num, den):
    """Bracket M*log(num/den) by inverse comparisons with exp."""
    check(num > 0 and den > 0)
    a, b = -M, 4*M
    while b-a > 1:
        m = (a+b)//2
        lo, hi = exp(m)
        if hi*den <= R*num:
            a = m
        elif lo*den >= R*num:
            b = m
        else:
            a, b = m-1, m+1
            break
    check(exp(a)[1]*den <= R*num <= exp(b)[0]*den)
    return a, b


def emit_array(name, values):
    print('constexpr long long', name, '[] = {', ', '.join(map(str, values)), '};')


def main():
    check(M % J == 0 and all(b % J == 0 for b in B))
    first = []
    for d in range(6):
        num, den = L*S**d, S*(S+U)**d
        first.append(log(den+num, den)[0]*J // M)
    last = ceil(log(S+U, S)[1]*J, M)
    check(30 <= min(first) <= max(first) < last <= 683)
    t_low = log(S+L, S)[0]
    t_high = log(S+U, S)[1]
    log_ratio = log(L, U)[0]
    leaf = [b*(t_low if b >= 0 else t_high)//M for b in B]
    correction = [ceil(min(0,b)*log_ratio, M) for b in B]
    check(all(0 <= c <= S for c in correction))
    print('constexpr long long S = %d, T = %d, J = %d;' % (S, T, J))
    print('constexpr int Last = %d;' % last)
    emit_array('First', first)
    emit_array('Slope', B)
    emit_array('Leaf', leaf)
    emit_array('Correction', correction)
    print('struct Bound { long long p_lo, p_hi, f_lo, f_hi; };')
    print('constexpr Bound Grid[] = {')
    for j in range(last+1):
        if j < min(first):
            print('  {},')
            continue
        a, b = exp(j*(M//J))
        # p=(e^t-1)/e^t. s=log(U/(e^t-1)) with U in real units.
        p = (R*(a-R)//a, ceil(R*(b-R), b))
        s = (log(U*R, S*(b-R))[0], log(U*R, S*(a-R))[1])
        check(29*R//1000 <= p[0] <= p[1] < R//2)
        check(-M <= s[0] <= s[1] <= 4*M)
        f = [i*k for i,k in product(p,s)]
        g = (p[0]*T//R, ceil(p[1]*T,R),
             min(f)*T//(R*M), ceil(max(f)*T,R*M))
        check(0 < g[0] <= g[1] <= T//2 and -2*T <= g[2] <= g[3] <= 2*T)
        check(g[1]-g[0] <= 2 and g[3]-g[2] <= 2)
        print('  {%d, %d, %d, %d},' % g)
    print('};')
    print('Grid starts for d=0,...,5:', *first, '  Last:', last, file=sys.stderr)


if __name__ == '__main__':
    main()
