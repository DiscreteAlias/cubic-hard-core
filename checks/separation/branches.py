"""Regenerate the exact data required from the ball of radius five."""
from events import *
import sys
tests={
'A':((1,-1,-1),[(-3,0,0)],[(-2,-1,0),(-2,0,-1),(-2,0,1),(-2,1,0),(0,-3,0),(0,0,-3),(3,0,0)]),
'T1':((1,2,0),[(-3,0,0),(0,-3,0)],[(-2,-1,0),(-2,0,-1),(-2,0,1),(-1,-2,0),(0,-2,-1),(0,-2,1),(0,3,0),(2,1,0)])
}
def jobs():
    yield 'all',-1,{}
    for name,(q,active,inactive) in tests.items():
        assert q not in active+inactive and norm(q)==3
        for b in [0,1]:yield name,b,{q:b,**dict.fromkeys(active,1),**dict.fromkeys(inactive,0)}
def ask():
    for row in raw:print(*(n for a in row.split()[:5] for n in (Q(a).numerator,Q(a).denominator)))
    for tag,b,pins in jobs():
        print(tag,b,1,len(pins),10)
        for t,x in pins.items():print(*t,x)
        print(*I)
def ask2():
    print(len(I))
    for i in I:print(i,*(n for a in raw[i].split()[:5] for n in (Q(a).numerator,Q(a).denominator)))
    yield_all=[{}]+[{(0,0,0):1},{(0,0,2):1},{(0,1,1):1}]+[p for tag,b,p in jobs() if tag!='all']
    for t,pins in enumerate(yield_all):
        print(t,0,0,len(pins))
        for v,b in pins.items():print(*v,b)
def check():
    other={}
    for line in (base/'diagonal.txt').read_text().splitlines():
        j,u,v,i,n=map(int,line.split())
        assert i in I and u==v==0 and j in range(8) and (j,i) not in other
        other[j,i]=n
    assert len(other)==80
    for i in I:
        z=[Z[i]]+[cnt['all',-1,i][1+W.index(t)] for t in [(0,0,0),(0,0,2),(0,1,1)]]+[cnt[tag,b,i][0] for tag,b,pins in jobs() if tag!='all']
        assert z==[other[j,i] for j in range(8)]
        for tag,b,pins in jobs():
            item=cnt[tag,b,i]
            assert all(item[1+W.index(t)]==item[0]*x for t,x in pins.items())
    print('PASS both exact counters agree on all 80 inputs')
if __name__=='__main__':globals()[sys.argv[1]]()

