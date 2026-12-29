#!/usr/bin/env python3
"""Export the active rational fields to the integer counter."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import prod
import sys

types = [(5,0,0),(4,1,0),(3,2,0),(3,1,1),(2,2,1)]
def read(path):
    for i, line in enumerate(Path(path).read_text().splitlines()):
        *act, w, d = line.split()
        w, d = F(w), (None if d == '*' else F(d))
        if w or d != 0:
            yield i,tuple(map(F, act)),w,d
if __name__ == '__main__':
    vertices=[v for v in product(range(-5,6),repeat=3) if sum(map(abs,v))<=5]
    for i,acts,_,_ in read(sys.argv[1]):
        factors={v:(2 if sum(map(abs,v))<5 else
                    (lambda a:a.numerator+a.denominator)(acts[types.index(tuple(sorted(map(abs,v),reverse=True)))]) )
                 for v in vertices}
        assert all(0<=a<=1 for a in acts) and len(acts)==5
        assert prod(factors.values()) < 2**448
        for h in range(-5,6,2):
            assert prod(factors[v] for v in vertices if sum(map(abs,v))==5 and sum(v)==h) < 2**64
        print(i,*(k for a in acts for k in (a.numerator,a.denominator)))
