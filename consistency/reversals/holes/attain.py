"""Replay exact peak witnesses by deletion in the actual induced graph.

Usage: python3 -B attain.py peaks.log
This checks the lower bounds and the geometry independently of the upper search.
"""
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("assertions required")

O, X, Y, NY, Z, NZ = (0,0,0), (1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1)
order = (X, NZ, NY, Z, Y)
unit = (*order, (-1,0,0))


def add(p, q):
    return tuple(a+b for a, b in zip(p, q))


def adjacent(p):
    return {add(p, d) for d in unit}


def layer(s):
    return set().union(*(adjacent(p) for p in s))


def select(points, mask):
    assert 0 <= mask < 1 << len(points)
    return {p for i, p in enumerate(sorted(points)) if mask >> i & 1}


def check(turn, h, hole, numerator, denominator, mu, mw):
    root = Y if turn == 1 else NY
    # Determine both levels from reachability before any ordered deletion.
    visible = layer(order) - {O}
    first = adjacent(root) - {O}
    holes = sorted(visible-first)
    assert len(visible) == 17 and len(holes) == 12
    assert 0 <= h <= 12 and hole == (holes+[O])[h]
    core = {O, *order} | visible
    u = layer(first) - core - {(-1,0,0)}
    w = layer(visible) - core - {(-1,0,0)} - u
    assert (len(u), len(w)) == (13, 24)
    source = {O, *order} | (visible - {hole}) | select(u, mu) | select(w, mw)
    prefix = {O, *order[:order.index(root)]}
    assert (source-prefix) & adjacent(root) == first
    sites = sorted(source)
    bit = {p: 1 << j for j, p in enumerate(sites)}

    def bits(points):
        return sum(bit[p] for p in points if p in bit)

    nbr = [bits(adjacent(p)) for p in sites]

    @cache
    def count(mask):
        # Branch on a maximum-degree vertex. With no edges all subsets work.
        m = mask
        degree = kill = 0
        while m:
            low = m & -m
            adj = nbr[low.bit_length()-1] & mask
            d = adj.bit_count()
            if d > degree:
                degree, kill, closed = d, low, low | adj
            m ^= low
        if not degree:
            return 1 << mask.bit_count()
        return count(mask ^ kill) + count(mask ^ closed)

    child = bits(source - prefix)
    z = count(child)

    def joint(*pins):
        chosen = set(pins)
        assert chosen <= first and not layer(chosen) & chosen
        return Fraction(count(child & ~bits(chosen | layer(chosen))), z)

    # Conditioning the source on prefix vacancies gives exactly the child odds.
    occupied = count(child & ~bits({root} | first))
    vacant = count(child ^ bit[root])
    odds = Fraction(occupied, vacant)
    assert occupied + vacant == z
    assert Fraction(1, 32) <= odds <= 1
    # Independently factor the odds into successive vacancy probabilities.
    remaining = child ^ bit[root]
    factored = Fraction(1)
    for p in sorted(first):
        one = count(remaining & ~bits({p} | adjacent(p)))
        remaining ^= bit[p]
        zero = count(remaining)
        factored *= Fraction(zero, zero + one)
    assert factored == odds

    if turn == 1:
        v = (-174476 - 602664*joint((-1,1,0)) + 607393*joint((0,1,1))
             - 267370*joint((0,2,0), (0,1,-1)))
    else:
        v = -200206 + 994072*joint((1,-1,0)) - 483356*joint((0,-1,-1))
    assert denominator > 0 and gcd(numerator, denominator) == 1
    assert (v.numerator, v.denominator) == (numerator, denominator)
    count.cache_clear()
    return odds, v


def main(path):
    seen = {}
    turn = None
    for line in Path(path).read_text().splitlines():
        if line.startswith("turn "):
            turn = int(line.split()[1])
            assert turn in (1, 2)
            continue
        h, x, y, z, n, d, mu, mw, trials = map(int, line.split())
        assert 1 <= trials <= 8192 and (turn, h) not in seen
        odds, v = check(turn, h, (x,y,z), n, d, mu, mw)
        seen[turn, h] = v
        print(turn, h, 'odds', odds, 'V', v)
    assert set(seen) == set(product((1, 2), range(13)))
    print('26 direct induced-graph checks PASS')


if __name__ == '__main__':
    main(sys.argv[1])
