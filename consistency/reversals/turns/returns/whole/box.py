"""Exact independent check of the complete-turn numerical bounds at unit activity."""
from functools import lru_cache
from itertools import product
from math import prod

if not __debug__:
    raise SystemExit('Enable assertions')
scale, gamma = 10**6, 1115300
caps = ((31250,), (171573,191356), (211786,224487,236204),
        (229981,239541,248389,256498), (240369,), (247088,))
for d, bounds in enumerate(caps):
    if d == 0:
        assert 32*bounds[0] == scale
        continue
    for r, cap in enumerate(bounds):
        c = [gamma]*r + [scale]*(d-r)
        # Maximize t^d (sum(c)-cap-d*t) at t=(sum(c)-cap)/(d+1).
        assert (sum(c)-cap)**(d+1) <= cap*prod(c)*(d+1)**(d+1)

cases = [(2,3,1,32900,238504,264703),
         (3,2,1,19300,250921,253393),
         (3,2,2,14300,247960,252467)]
corners = tuple(product(range(2), repeat=3))


def check(case, early):
    a,b,n,fee,L,R = case
    r = a if early else b
    c = [gamma]*r + [scale]*(3-r)

    @lru_cache(None)
    def value(D, x, y, z):
        # 10^6 D^4 times the polynomial at (x,y,z)/D.
        Q = (D-x)*(D-y)*(D-z)
        mass = Q*(c[0]*x+c[1]*y+c[2]*z)
        if early:
            return (D**3+Q)*(L*D+fee*(x+(y if n==2 else 0))) - mass
        num = x*D if n==1 else x*D+(D//2-x)*z
        return (D**3+Q)*R*D - mass - fee*num*D**2

    boxes = [(2,0,0,0)]
    leaves = depth = 0
    while boxes:
        D,x,y,z = boxes.pop()
        v = min(value(D,x+i,y+j,z+k) for i,j,k in corners)
        assert v > 0 and D < 2**20
        # In each variable the quadratic coefficient of the unscaled
        # polynomial is at most gamma/scale. On a box of side 1/D,
        # multilinear interpolation loses at most 3 gamma/(4 scale D^2).
        if 4*v > 3*gamma*D**2:
            leaves += 1
            depth = max(depth,D.bit_length()-2)
        else:
            boxes.extend((2*D,2*x+i,2*y+j,2*z+k) for i,j,k in corners)
    return leaves,depth


for i, case in enumerate(cases):
    a,b,n,fee,L,R = case
    total = L+n*R+caps[5][0]+(2-n)*caps[3][2]
    assert total <= 999982
    print('test',i,'early',check(case,True),'late',check(case,False),'total',total)
