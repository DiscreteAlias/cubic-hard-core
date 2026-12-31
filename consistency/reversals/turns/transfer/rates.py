"""Outward rational checks for the pressure and two gap arguments."""
from fractions import Fraction as Q

if not __debug__:
    raise ArithmeticError("enable assertions")

# Upper bound for x**n by binary powers on the scale 10**40.
def up(x,n):
    s = 10**40
    a = -(-x.numerator*s//x.denominator)
    y = s
    while n:
        if n & 1:
            y = -(-y*a//s)
        a = -(-a*a//s)
        n //= 2
    return Q(y,s)

q9 = Q(99929867,10**8)
q10 = Q(99993865,10**8)
c = Q(10000273,10**7)
assert Q(999850,10**6)*c < q10*q10
assert up(40*up(q10,60122),5258)*up(1/c,60122-5258)<1
print("E10 frequency above 1/60122")

# The margins use the unnormalized terminal proposal.
r0,r = Q(9963,10000),Q(996288,10**6)
assert Q(54*18,19)/r0 < 52
assert 18*(r0-r) < Q(9132284,10000*2**22)
clip = Q(43905,1000)
assert r0*Q(43903496,10**6) < r*clip
reverse = Q(45782,10**6)
assert reverse*clip>1
B = 40*clip*reverse
C = Q(79406,1000)
for q, end, b, rate, n, cut in [
    (q9,18000,284400,99656140,3646,19300),
    (q10,205000,289300,99656198,3652,220000),
]:
    assert B-r/q**2 < C
    R = Q(rate,10**8)
    assert r+C*max(up(q,30)/b,up(q,end+1)) < R
    assert b*up(R,n)<1
    assert r+C*up(q,cut+1)+Q(36,10000)<1
    print("From 30 through",end,"above",Q(1,n),"sufficient test through",cut)

assert 40*Q(5083,1000)*Q(2446,1000)<498
assert Q(1,2)-Q(693148,6000000)>Q(38,100)
assert Q(72,100)*Q(693148,10**6)<Q(1,2)
a,l = Q(1235440,10**6),Q(741264,10**6)
z = Q(965,1000)
assert a**7*l**5<1 and a*l<1
for low,high in [(4,34),(35,44),(45,51)]:
    assert 0 < 1-z/q9**low
    assert (1-z/q9**low)**2 * a**(high-2)*l < 1
assert q9**52 < z
for tau,b,rate,n,end,degree,budget in [
    (9470,117600,951087,233,16700,0,521),
    (9878,564000,988653,1161,19000,2,113),
]:
    t,R = Q(tau,10000),Q(rate,10**6)
    threshold = Q(11153,10000)*t*t
    assert a**degree<threshold**5
    assert t+498*z/b<R and b*up(R,n)<1
    assert up(q9,end+1)<z/b
    assert t+Q(budget,10000)+498*up(q9,19001)<1
    print("Excess above",threshold,"by",end,"fraction above",Q(1,n))
