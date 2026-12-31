"""Check the scalar bounds and the physical example for the signed test."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit("run python3 -IB shifts.py physical.log")

c = F(997443, 10**6)
assert c*c/(1-F(5, 1000)) < F(9999, 10000)
G = [F(x, 10**6) for x in [0, 166667, 211786, 229981, 240369, 247088]]
for d in range(1, 6):
    t = max(F(1, 2), (d-G[d])/(d+1))
    assert t <= 1 and G[d]*(1+t**d) >= d*(1-t)*t**d
    assert G[d] > G[d-1]


def adjacent(x, y):
    return sum(abs(a-b) for a, b in zip(x, y)) == 1


def count(sites, v):
    assert v in sites
    valid = occupied = 0
    for n in range(len(sites)+1):
        for subset in combinations(sites, n):
            if not any(adjacent(x, y) for x, y in combinations(subset, 2)):
                valid += 1
                occupied += int(v in subset)
    return F(occupied, valid), (occupied, valid)

def stem(word):
    """Place a first root edge, then a word of extra moves."""
    orders=('04231','02431','20431','03241','03421')
    axis=(1,2,-2,3,-3)
    def rotate(frame,k):
        return frame[abs(k)-1]*(1 if k>0 else -1)
    def step(x,k):
        y=list(x)
        y[abs(k)-1]+=1 if k>0 else -1
        return tuple(y)
    frame=(1,2,3)
    pos=(0,0,0)
    vertices=[(-1,0,0),pos]
    deleted={vertices[0]}
    last=0
    for code in word:
        j=int(code)
        deleted.add(pos)
        for a in orders[last].split(code)[0]:
            deleted.add(step(pos,rotate(frame,axis[int(a)])))
        pos=step(pos,rotate(frame,axis[j]))
        assert pos not in deleted
        vertices.append(pos)
        if j:
            k=5-abs(axis[j])
            if (32262998>>(5*last+j))&1:
                k=-k
            frame=(rotate(frame,axis[j]),frame[0],rotate(frame,k))
        last=j
    succ={j:step(pos,rotate(frame,axis[j])) for j in range(5)}
    avail={j:y for j,y in succ.items() if y not in deleted}
    return vertices,avail,deleted


def read(word):
    records = [s.split() for s in Path(sys.argv[1]).read_text().splitlines()
               if s.startswith("row "+word+" ")]
    assert len(records) == 1 and len(records[0]) == 16
    v, i, w, a, *pairs = map(int, records[0][2:])
    weights = pairs[::2]
    centers = [F(z, 2**58) for z in pairs[1::2]]
    return v, i, w, F(a, 2**58), weights, centers


eps = F(1, 10**9)
v, i, w, center, W, P = read("00000")
assert (v, i) == (10, 8) and min(W) > 0
bound = G[5]*(center+eps)*sum(F(x, w)**2/(y-eps) for x, y in zip(W, P))
assert bound < F(9987, 10000)**2
print("Straight row 10 upper ratio below 0.9987")

word = "10143"
vertices, arms, deleted = stem(word)
s = vertices[-1]
assert len(set(vertices)) == len(vertices) == 7 and s == (1, 1, -1)
assert set(arms) == {0, 1, 3, 4} and set(vertices[:-1]) <= deleted
shell = {(2, 0, -1), (1, -1, -1), (1, 0, -2),
         (0, 1, -2), (-1, 1, -1), (2, 1, 0)}
assert not (shell & deleted) and len(shell) == 6
assert not (set(arms.values()) & deleted)
assert all(sum(abs(a-b) for a, b in zip(z, s)) == 2 for z in shell)
paths = {j: {x for x in shell if adjacent(x, y)} for j, y in arms.items()}
assert set.union(*paths.values()) == shell and sum(map(len, paths.values())) == 9
assert len(paths[1]) == len(paths[4]) == 2
assert all(any(paths[j] & paths[k] for k in arms if k != j) for j in (1, 4))
sites = shell | set(arms.values()) | {s}
assert len(sites | set(vertices)) == 17
p, root = count(sites, s)
assert root == (64, 218)
sites.remove(s)
probs = {}
for j in (0, 3, 4, 1):  # Order 03241 after symbol 3, with 2 absent.
    probs[j], counts = count(sites, arms[j])
    sites.remove(arms[j])
    print("child", j, *counts)
assert probs == {0: F(12, 77), 1: F(1, 5), 3: F(3, 13), 4: F(1, 5)}

v, i, w, center, W, P = read(word)
assert (v, i) == (434728, 24367)
assert {j for j in range(5) if W[j]} == set(arms)
ratio = p*sum(W)/w
assert ratio > F(161, 100)
scale = 10**10
lower = 0
for j, pj in probs.items():
    term = p*pj*(center-eps)/(P[j]+eps)
    assert term > 0
    lower += F(W[j], w)*F(isqrt(int(term*scale**2)), scale)
assert lower > F(1056, 1000)
print("17 sites, nine paths, six exits, one-step ratios above 1.61 and 1.056")
