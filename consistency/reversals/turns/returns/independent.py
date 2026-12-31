"""An independent rational check of the older one-vertex and tail constants."""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O")

# If a is a degree upper bound then a - ((d-a)/(d+1))**(d+1)
# is the unconstrained minimum of the test polynomial on t >= 0.
# For d = 1 its minimizing point is below the physical interval.
C = 510_000_000
M = 10**6
assert 166667*6 > M
for d, majorant, root, curvature in (
    (2, 211786, 403928, 376),
    (3, 229981, 307495, 279),
    (4, 240369, 248073, 229),
    (5, 247088, 207847, 197),
):
    s = Q(root, M)
    g = lambda x: (d+1)*x - 1 - (1-x)**(d+1)
    assert g(s) < 0 < g(s + Q(1, M))
    assert majorant*(d+1)**(d+1)*M**d > (d*M-majorant)**(d+1)
    lower = Q(1, 33)
    def truncate_sqrt(x):
        a = Q(isqrt((x.numerator*M*M)//x.denominator), M)
        assert a*a <= x
        return a
    alpha = (truncate_sqrt(lower)+truncate_sqrt(s))**2/(2*(1-s)+4*(s-lower)/3)
    beta = 2*s/(1-s)
    # This lower bound is valid because the denominator is decreasing,
    # the numerator increasing, and alpha, beta > 0.
    assert 0 < alpha <= beta
    certified = d*alpha*beta/(d*alpha*beta+(d-1)*beta+alpha)
    assert curvature*M < 1000*int(M*certified)
    print("degree", d, "curvature at least", int(M*certified), "/ 1000000")
assert Q(1, 58)**2 < Q(1, 33*100)
assert Q(40*65*58,100) < Q(3*C,M)
assert Q(99929867, 10**8)**1000 < Q(49581,100000)
assert C*Q(49581,100000)**40 < Q(1,3000)
for m, upper, r, rho, cost, frequency, chunk in (
    (12, 825719, 9100, 9160, 10**11, 300, 72),
    (15, 983085, 9920, 9930, 10**12, 4000, 61),
    (16, 994263, 9972, 9976, 10**13, 12500, 50),
):
    assert upper*100 < r*r
    assert Q(rho-r,10000) > Q(1,3000)+Q(C,cost)
    assert frequency%10 == 0
    assert Q(rho,10000)**(frequency//10) < Q(chunk,1000)
    assert cost*Q(chunk,1000)**10 < 1
    print("horizon", m, "tail and frequency constants verified")
