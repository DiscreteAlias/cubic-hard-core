"""Frequency consequences for two short-return weights bounded between 1/72 and 1."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("enable assertions")
q=Q(99929867,10**8)
C=660000
assert 40*Q(65,100)*72 < C*Q(287,100000)
assert C*q**40001 < Q(43,10**8)
for m,r,b,rho,n in [
    (16,9210,200000000,924301,243),
    (17,9238,200000000,927101,253),
    (20,9320,200000000,935301,286),
    (23,9539,200000000,957201,438),
    (26,9761,1000000000,976761,882),
    (27,9795,1000000000,980161,1035),
    (28,9893,1000000000,989961,2055),
]:
    assert Q(r,10000)+Q(43,10**8)+Q(C,b)<Q(rho,10**6)
    assert b*rho**n<10**(6*n)
    print("gaps",m+1,"through 40000, fraction > 1 /",n,"frequency > 1 /",5258*n)
