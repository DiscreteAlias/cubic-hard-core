"""Exact shell-four loss certificate. Execute after compiling and running data.cpp."""
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
from math import prod
from functools import lru_cache

if not __debug__:
    raise RuntimeError('Do not disable assertions')

def shape(x):
    a,b,c = sorted(map(abs,x),reverse=True)
    return 100*a + 10*b + c

def adjacent(x,y):
    return sum(abs(a-b) for a,b in zip(x,y)) == 1

S = [[x for x in product(range(-i,i+1),repeat=3) if sum(map(abs,x))==i]
     for i in range(5)]
N = {x:[y for y in S[i+1] if adjacent(x,y)] for i in range(1,4) for x in S[i]}
F = {j:{v for v in S[2] if adjacent(v,j)} for j in S[3]}
T = [{v for i,x in enumerate(S[1]) if (mask>>i)&1 for v in N[x]}
     for mask in range(64)]

def load():
    out = {}
    for line in Path(__file__).with_name('counts.txt').read_text().splitlines():
        index,*rest = line.split()
        terms = list(map(int,rest))
        length = 1 if index=='W' else 2
        key = (index,*terms[:-length])
        value = Q(*terms[-length:])
        assert out.setdefault(key,value)==value
    return out
C = load()
p4,p5 = C['p',4],C['p',5]
assert p4 == C['W',0]/(C['W',0] + sum(C['W',i] for i in range(64)))
D = p4-p5
assert Q(365326397,10**9)<D<Q(365326398,10**9)
assert D+Q(1,65)>Q(38,100)
assert p5<Q(481,10**4)

# Multipliers in exp(sum_j b_j A_j) for each incident deletion.
def b(j,k):
    return Q({(300,400):298,(300,310):270,(210,310):548,
              (210,220):519,(210,211):441,(111,211):879}
             [shape(j),shape(k)],10000)

def exp_upper(x):
    # Exponential series, bounding the tail using a geometric series.
    assert 0<=x<=1
    y=t=Q(1)
    for i in range(1,12):
        t*=x/i
        y+=t
    return y+t*x/(12-x)

def check_multiplier():
    for j in S[3]:
        d=len(N[j])
        for r in range(1,d+1):
            for A in combinations(N[j],r):
                l=Q(1,2**(d-r))
                if r==1:
                    z=(1+l)/(1+l*C['k',shape(j),shape(A[0])])
                else:
                    z=(1+l)/(1+C['j',shape(j)])
                assert exp_upper(sum(b(j,k) for k in A))<=z
    for v in S[2]:
        assert C['v',shape(v)]<=Q(5,8)
        assert sum(b(j,k) for j in N[v] for k in N[j])<=Q(92,100)

@lru_cache(maxsize=None)
def tilt_fraction(types):
    # Right Riemann sum for the decreasing function in the proof.
    if not types:
        return Q(0)
    n=32
    val=Q(0)
    for i in range(1,n+1):
        z=exp_upper(Q(92*i,100*n))
        y=1
        for v in types:
            u=C['v',v]
            y*=u*z/(1-u+u*z)
        val+=((1-y)*10**10)//1
    return Q(val,n*10**10)

def loss(j,weights,neighbors=None):
    A=F[j] if neighbors is None else neighbors
    return sum(w*tilt_fraction(tuple(sorted(shape(p) for p in A&t)))/
               2**len(A-t) for w,t in zip(weights,T))

def verify():
    check_multiplier()
    # Uniform incidence constants used by screen.cpp.
    uniform = [Q(1, 2**len(t)) for t in T]
    assert p4 > Q(397, 1000)
    assert Q(801430887759, 25149948757534)+Q(365326397, 10**9)>Q(397,1000)
    for j in S[3]:
        gain = p4*Q(397,1000)*loss(j,uniform)
        floor = Q({300:55000,210:187000,111:445000}[shape(j)],10**9)
        assert all(gain*b(j,k) >= floor for k in N[j])
    # Radius-two bound is another input of screen.cpp.
    occupied = 2**18
    total = sum(2**(18-len(t)) for t in T)+occupied
    assert Q(occupied,total) <= Q(450908116,10**9)
    weights=[C['W',m]/C['W',0] for m in range(64)]
    gains={j:loss(j,weights) for j in S[3]}
    cost={400:74,310:405,220:598,211:1009}
    print('Full p4 - p5 =',D)
    for k in S[4]:
        z=sum(b(j,k)*gains[j] for j in S[3] if k in N[j])
        bound=p4*Q(38,100)*z
        floor = {400:124,310:585,220:895,211:1693}[shape(k)]
        assert bound >= Q(floor,10**6) > Q(cost[shape(k)],10**6)
        if k[0]>=k[1]>=k[2]>=0:
            print(shape(k),'p4 loss at least',int(bound*10**6),
                  'vs p5 loss at most',cost[shape(k)],'millionths')
if __name__=='__main__':
    verify()
