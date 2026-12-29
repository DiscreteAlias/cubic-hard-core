"""Check the physical claims for the two off-horizon conflicts."""
import sys, pathlib
from functools import lru_cache
# Signed axis numbers, with the ordering transcribed in symbol coordinates.
ORDER = ("04231", "02431", "20431", "03241", "03421")
# Symbols 1,2,3,4 respectively. Symbol 0 always preserves the frame.
FLIP = ("--+-", "-+--", "-++-", "++--", "----")
INITIAL = ((0, 0, 0), (1, 2, 3), frozenset({(-1, 0, 0)}))


def shift(pt, axis):
    q = list(pt)
    q[abs(axis) - 1] += 1 if axis > 0 else -1
    return tuple(q)


def state(w):
    return children(w[:-1])[w[-1]] if w else INITIAL


def point(w):
    return state(w)[0]


@lru_cache(None)
def children(w):
    pt, frame, gone = state(w)
    x, y, z = frame
    prev = int(w[-1]) if w else 0
    moves = (x, y, -y, z, -z)
    gone = gone | {pt}
    out = {}
    for s in ORDER[prev]:
        k = int(s)
        to = shift(pt, moves[k])
        if to in gone:
            continue
        axes = frame
        if k:
            remaining = z if k <= 2 else y
            axes = (moves[k], x, remaining if FLIP[prev][k - 1] == "+" else -remaining)
        out[s] = (to, axes, gone)
        gone = gone | {to}
    return out


assert __debug__
def l1(a,b):
    return sum(abs(i-j) for i,j in zip(a,b))
def check(line):
    r=line.split()
    assert r[0]=='mode' and r[2]=='anchor' and r[4]=='target' and r[8]=='routes' and r[11]=='and'
    assert r[14:]==['both','legal']
    m=int(r[1]);w=r[3]
    x,frame,gone=state(w)
    local=tuple(map(int,r[5:8]))
    target=list(x)
    for u,h in zip(frame,local):
        target[abs(u)-1]+=h*(1 if u>0 else -1)
    target=tuple(target)
    assert target not in gone and l1(x,target)==4
    assert {r[10],r[13]}=={'1','0'}
    for suffix,chosen in [(r[9],r[10]),(r[12],r[13])]:
        assert len(suffix)==4
        path=[point(w+suffix[:i]) for i in range(5)]
        assert path[-1]==target
        assert all(l1(y,target)==4-i for i,y in enumerate(path))
        print('mode',m,'prefix',w,'legal suffix',suffix,'retained',chosen,'absolute coordinates',path)
    return m
seen=set()
for name in sys.argv[1:]:
    for l in pathlib.Path(name).read_text().splitlines():
        if ' anchor ' in l: seen.add(check(l))
assert {1540,1550}<=seen
