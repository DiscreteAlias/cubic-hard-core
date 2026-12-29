"""Fix a first-shell vacancy, the second-shell site and eight outer sites. Vary the other first-shell site."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from sys import argv
assert __debug__
def norm(x):return sum(map(abs,x))
ball=sorted(x for x in product(range(-3,4),repeat=3) if norm(x)<=3)
o=(0,0,0)
rows=Path('candidate/weights.txt').read_text().splitlines()
fields=[i for i,s in enumerate(rows) if Q(s.split()[5])]
assert fields==list(range(9))+[37] and len(rows)==51
def blocks():
    q=(2,1,0)
    on=[(0,-3,0),(0,0,-3)]
    off=[(-3,0,0),(-2,-1,0),(-1,-2,0),(0,3,0),(3,0,0)]
    from second import V
    for j,(a,c) in enumerate([(12,3),(49,3),(25,3),(12,8),(49,8),(30,8)]):
        for t,b in product((0,1),repeat=2):
            pins={**dict.fromkeys(on,1),**dict.fromkeys(off,0),q:b,V[c]:t,V[a]:0}
            assert len(pins)==10
            yield 2*j+t,b,pins
def request(mode):
    for row in rows:print(*(n for v in row.split()[:5] for n in (Q(v).numerator,Q(v).denominator)))
    for j,b,pins in blocks():
        if mode:pins[o]=1
        print(j,b,1,len(pins),len(fields))
        for t,x in sorted(pins.items()):print(*t,x)
        print(*fields)
if __name__=='__main__':request(int(argv[1]))
