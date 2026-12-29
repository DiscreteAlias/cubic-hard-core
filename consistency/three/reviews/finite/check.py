"""Exact controls for stopping, quotient arithmetic and the response theorem."""
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
import re
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Enable assertions")
HERE = Path(__file__).resolve().parent
BASE = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else HERE.parents[1]
WALKS = Path(sys.argv[2]).resolve() if len(sys.argv)>2 else BASE.parents[1]/"mixing"/"walks.cpp"
S = 2**52


def summary():
    s = (BASE / "finite.log").read_text()
    row = re.search(r"VERIFIED (\d+) rows, minimum integer margin (\d+), root L=(\d+)/(\d+) U=(\d+)/(\d+) gap=(\d+)/(\d+)", s)
    n, margin, l, a, u, b, g, c = map(int, row.groups())
    assert n == 20022060 and margin >= 56278 and a == b == c == S
    assert 0 <= l < u <= S and g == u-l and F(g,S)>F(3,50)
    assert "finite round 2 misses 0 minSlack 45036\n" in s
    assert "UNPINNED FINITE COMPLETIONS VERIFIED, extra height at most 41" in s
    d = F(1,81*10**9)
    assert F(margin,S+margin)>d
    r = F(1,6000)
    # d/2 + (2/3)x^3 - x/18000000 = (2/3)(x-r)^2(x+2r)
    assert d/2 == 4*r**3/3 and 2*r*r == F(1,18000000)

    def logs(q):
        z = (q-1)/(q+1)
        assert 0<z<1
        lower = 2*(z+z**3/3)
        return lower, lower+2*z**5/(5*(1-z*z))

    w = logs(F(S-l,S-u))[0]
    B = logs(F(64,33))[1]
    assert w>F(79,1000) and B<F(663,1000)
    assert w/(5*B)*F(33,64)**2>F(63,10000)
    assert w/20*F(33,64)>F(2,1000)
    print("Recorded finite summary and rational response constants passed")


# Signed axes in physical coordinates. The order is given in symbol numbers.
ORDERS = ("04231","02431","20431","03241","03421")
FLIPS = ("--+-","-+--","-++-","++--","----")
O = (0,0,0)
F0 = (1,2,3)


def step(v, axis):
    w = list(v)
    w[abs(axis)-1] += 1 if axis>0 else -1
    return tuple(w)


def l1(v, w=O):
    return sum(abs(i-j) for i,j in zip(v,w))


def edge(v, frame, p, a):
    x,y,z = frame
    dirs = (x,y,-y,z,-z)
    deleted = {v,step(v,-x)}
    for k in map(int,ORDERS[p]):
        if k==a:
            break
        deleted.add(step(v,dirs[k]))
    if a:
        third = z if a<=2 else y
        if FLIPS[p][a-1]=="-":
            third = -third
        frame = (dirs[a],x,third)
    return step(v,dirs[a]), frame, deleted


def P(children):
    odds = prod((1-p for p in children),start=F(1))
    return odds/(1+odds)


def stop(v, frame, p, mask):
    children = []
    for a in range(5):
        w,f,gone = edge(v,frame,p,a)
        if w in mask:
            sub = {t for t in mask-gone if l1(t,w)<=3}
            assert w in sub and len(sub)<len(mask)
            children.append(stop(w,f,a,sub))
    return P(children)


BALL = sorted((v for v in product(range(-3,4),repeat=3) if l1(v)<=3),
              key=lambda v:(l1(v),v))
BIT = {v:1<<i for i,v in enumerate(BALL)}
BACK = (-1,0,0)
KNOWN = {v for v in BALL if l1(v,BACK)<=3}
assert len(KNOWN)==38 and len(BALL)==63


def bits(mask):
    return sum(BIT[v] for v in mask)


def probe():
    # Compile the unchanged arithmetic routines on tiny inputs.
    prefix = WALKS.read_text().split("Row key(")[0]
    geometry = (BASE/"coord.inc").read_text().replace('#include "frame.hpp"','')
    code = prefix+"\n"+geometry+"\n"+(HERE/"probe.cpp").read_text()
    masks = []
    star = {v for v in BALL if l1(v)<=1}-{BACK}
    for v in BALL:
        if v in KNOWN-{BACK}:
            masks.append(star|{v})
    # More than one turn is needed to query these sites.
    masks += [star|{v for v in KNOWN if 2<=l1(v)<=3 and v[i]==s}
              for i in range(3) for s in (-1,1)]
    rows = [(p,m) for p in range(5) for m in masks]
    request = "".join(f"{p} {bits(m)}\n" for p,m in rows)
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/"probe")
        subprocess.run(["g++","-O1","-std=c++17","-fopenmp","-I",str(BASE),
                        "-x","c++","-","-o",exe],input=code,text=True,check=True)
        result = subprocess.run([exe],input=request,capture_output=True,
                                text=True,check=True)
    out = iter(result.stdout.splitlines())
    for p,a in product(range(5),repeat=2):
        start,deleted,*carry = map(int,next(out).split())
        w,frame,gone = edge(O,F0,p,a)
        assert start==BIT[w] and deleted==bits(gone)
        for v,reported in zip(BALL,carry,strict=True):
            local = tuple((v[abs(i)-1]-w[abs(i)-1])*(1 if i>0 else -1)
                          for i in frame)
            expected = BIT.get(local,0) if v not in gone else 0
            assert expected==reported
    for p,m in rows:
        l,u = map(int,next(out).split())
        assert 0<=l<=S*stop(O,F0,p,m)<=u<=S
    print("Checked 25 x 63 carry images and",len(rows),"exact stops with one cache slot")
    text = "\n".join(out)
    assert "finite round 1 misses 0" in text
    bounds = [tuple(map(int,x)) for x in re.findall(r"bounds (\d+) (\d+) (\d+)",text)]
    assert [i for i,h,l in bounds]==[0,1,2]*2
    # The two A members stop at 1/33 and 1/25 respectively.
    lo = [F(1,33),F(1,33),F(1,2)]
    hi = [F(1,33),F(1,25),F(1,2)]
    graph = [[1,2,1,1,1],[1]*5,[]]
    for round_no in range(2):
        for i,h,l in bounds[round_no*3:round_no*3+3]:
            assert S*lo[i]-12<=h<=S*lo[i] and S*hi[i]<=l<=S*hi[i]+12
        lo = [max(lo[i],P(hi[j] for j in row)) for i,row in enumerate(graph)]
        hi = [min(hi[i],P(lo[j] for j in row)) for i,row in enumerate(graph)]
    print("Checked distinct stops in one class, repeated children and reversed leaf bounds")


def switches():
    # Four occurrences of the same row, plus one early leaf. Compute the
    # derivatives by exact polynomial differentiation and by individual flips.
    ends = (F(1,33),P([F(1,33)]*5))
    root = {x:P([ends[b] for b in x]+[F(1,2)]) for x in product((0,1),repeat=4)}
    deriv = [F(0)]*4
    flips = [F(0)]*4
    for x,px in root.items():
        k = sum(x)
        for j in range(4):
            y = x[:j]+(1-x[j],)+x[j+1:]
            py = root[y]
            for p in (px,py):
                assert abs(px-py)<=F(992,1089)*p
            if x[j]==0:
                flips[k] += py-px
        if k:
            deriv[k-1] += k*px
        if k<4:
            deriv[k] -= (4-k)*px
    assert deriv==flips
    print("Checked all 16 independent choices and the full derivative polynomial")


def brackets():
    # A three-level synthetic prefix ending in 100 independently chosen A's.
    # Every active sibling has the same virtual message. One leaf ends early.
    x = F(1,33)
    y = P([x]*5)
    target = F(1,4)
    pair = [(x,[F(1)]),(y,[F(1)])]
    D = [F(1)]
    for h,d in enumerate((5,5,4),1):
        extra = [F(1,2)] if d==4 else []
        target = P([target]*d+extra)
        L,U = (13,18) if extra else (17,28)
        assert F(L,100)<target<F(U,100)
        D = [F(1)]+[target*(d*t+(len(extra) if i==0 else 0)) for i,t in enumerate(D)]
        choices = []
        for i in range(d+1):
            kids = [pair[1]]*i+[pair[0]]*(d-i)
            p = P([v for v,_ in kids]+extra)
            levels = [F(1)]+[p*(sum(v[k] for _,v in kids)+(len(extra) if k==0 else 0))
                              for k in range(h)]
            choices.append((p,levels))
        j = next(i for i,q in enumerate(choices) if q[0]<=target)
        assert j>0
        pair = [choices[j],choices[j-1]]
        assert ((1-pair[0][0])/(1-pair[1][0]))**(2**h)<=F(64,33)
        for _,actual in pair:
            for k,(a,v) in enumerate(zip(actual,D,strict=True)):
                assert (a/v)**(2**h)>=F(33,64)**(2*(2**k-1))
    print("Checked bracketing and all path-sum bounds on a 100-occurrence cut")


if __name__=="__main__":
    summary()
    probe()
    switches()
    brackets()
