"""Independent diagonal counts for every normalization needed by the range certificate."""
import json,sys
from fractions import Fraction as Q
from pathlib import Path
from sample import ball,fields,rows,o
import leaders as L
assert __debug__
edges=[(i,j) for key,group in json.load(open('../pkg10/ten/candidate/dual.json')) if key[2]==-1 for i,j,m in group]
needed={t for e in edges for t in e}|set(fields)
extra=sorted(needed-set(fields))
assert len(extra)==3
groups=[fields,extra+fields[:-len(extra)]]
def request(j):
    print(10)
    for i in groups[j]:
        c=list(map(Q,rows[i].split()[:5]))
        print(i,*(x for q in c for x in (q.numerator,q.denominator)))
    print(0,0,0,0)
    print(1,0,0,len(ball))
    for v in ball:print(*v,0)
    print(2,0,0,1)
    print(*o,1)
def verify():
    expected={}
    for s in Path('../a11refit/lattice.txt').read_text().splitlines():
        z=s.split();i=int(z[0])
        if i not in needed:continue
        if z[1]=='all':
            assert len(z) in (5,67)
            expected[0,i]=int(z[3]);expected[2,i]=int(z[4+ball.index(o)] if len(z)==67 else z[4])
        if z[1]=='empty':expected[1,i]=int(z[3])
    assert len(expected)==3*len(needed)
    seen=set()
    for k,G in enumerate(groups):
        obs=[tuple(map(int,line.split())) for line in Path(f'proof/control{k}.txt').read_text().splitlines()]
        assert len(obs)==30 and {(b,i) for b,_,_,i,n in obs}=={(b,i) for b in range(3) for i in G}
        for b,t,y,i,n in obs:
            assert t==y==0 and expected[b,i]==n
            seen.add((b,i))
    assert seen==set(expected)
    print('fields',sorted(needed),'distinct totals',len(seen),'duplicate controls',60-len(seen))
    print('PASS all, empty and occupied-root counts for all range-certificate fields')
if __name__=='__main__':
    if sys.argv[1]=='request':request(int(sys.argv[2]))
    else:verify()

