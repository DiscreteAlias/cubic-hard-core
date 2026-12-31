"""Generate exact endpoint upper bounds for P, lower bounds for T and chord losses."""
from fractions import Fraction as F
from math import floor, ceil, factorial
from sys import argv

if not __debug__:
    raise RuntimeError("Enable assertions")
B,D=1<<24,1<<32
M,q=2048,int(argv[1])
assert q in (9400,9738,9875,9970)
eta=F(q,10000)
C=10**9

def values(x):
    # Lower/upper bounds on exp(-x) by alternating truncations at 43 and 44.
    u=a=F(1)
    for i in range(1,44):
        a*=-x/i
        u+=a
    v=u-a*x/44
    assert 0<u<=v<=1
    # The atanh series below is positive and truncated down.
    scale=2**80
    y=floor(u/(2+u)*scale)
    power=y
    total=0
    for j in range(1,38,2):
        total+=power//j
        power=power*y*y//(scale*scale)
    t=F(2*total,scale)
    return u/(1+u),v/(1+v),t

assert sum(F(694,1000)**i / factorial(i) for i in range(7)) > 2
S=8
print(M,q,S)
left=values(F(0))
for m in range(7*M//2):
    right=values(F(m+1,M))
    # For the entire cell P(1-P) is largest at the left.
    p=left[1]
    c=B*p*(1-p)/(8*M*M)
    print(floor(right[0]*C),ceil(left[1]*C),
          *(floor(S*(e[2]*B-c)) for e in (left,right)),
          *(ceil(e[1]*D) for e in (left,right)),ceil(S*2*c),
          *(ceil(e[1]*D/eta) for e in (left,right)),ceil(S*2*c/eta))
    left=right
