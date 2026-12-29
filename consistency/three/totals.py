"""Cross-check recorded integer summaries. Full replay regenerates all rows before this step."""
from pathlib import Path
from fractions import Fraction
import re,sys
assert __debug__ and len(sys.argv)==4
for name,(mode,raw,edge,n,th) in zip(sys.argv[1:],[(1540,58227567,209920789,20022060,'0.064'),(1550,58760342,211514246,20855220,'0.0605'),(1540,58227567,209920789,20022060,'0.060')],strict=True):
    s=Path(name).read_text()
    assert f'mode {mode} reachable {raw}\n' in s
    assert f'overlap verified edges {edge} site equalities {38*edge}\n' in s
    assert f'projected {n}' in s
    r=re.search(r'VERIFIED (\d+) rows, minimum integer margin (\d+), root L=(\d+)/(\d+) U=(\d+)/(\d+) gap=(\d+)/(\d+)',s)
    m,sl,l,b,u,c,g,d=map(int,r.groups())
    assert m==n and sl>0 and 0<=l<u<=d and b==c==d==2**52 and g==u-l
    assert Fraction(g,d)>Fraction(th)
    if th=='0.060':
        assert sl>=56278
        z=Fraction(u-l,2*d-l-u)
        assert 2*(z+z**3/3)>Fraction(79,1000)
        assert 'finite round 2 misses 0 minSlack ' in s
        assert 'UNPINNED FINITE COMPLETIONS VERIFIED, extra height at most 41' in s
    else:
        assert f'PERSISTENT GAP VERIFIED mode {mode}' in s
        odds=re.search(r'box scale \S+ min slack (\d+) / (\d+) rate .* seed (\d+) (\d+)',s)
        a,z,x,y=map(int,odds.groups())
        assert a>0 and z==10**16 and 0<x<y<z
        assert Fraction(y,y+z)-Fraction(x,x+z)>Fraction(3,10000)
    print(Path(name).name,'root probability gap',g,'/',d,'>',th)
