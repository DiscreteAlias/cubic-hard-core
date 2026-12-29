"""Unconditioned masses and two occupied-site counts for each of the 51 fields."""
from fractions import Fraction as Q
from pathlib import Path
import sys
raw=Path(__file__).with_name('fields.txt').read_text().splitlines()
assert len(raw)==51
other=sys.argv[1]=='independent'
if other:print(51)
for i,row in enumerate(raw):print(*([i] if other else []),*(n for a in row.split()[:5] for n in (Q(a).numerator,Q(a).denominator)))
if not other:
    print('all -1 1 0 51')
    print(*range(51))
else:
    print(0,0,0,0)
    for i,x in enumerate([(0,0,0),(0,0,2)],1):
        print(i,0,0,1)
        print(*x,1)
