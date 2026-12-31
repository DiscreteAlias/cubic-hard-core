"""Independent exact powers for the existing constants and refined switches."""
from fractions import Fraction as F

if not __debug__:
    raise ArithmeticError("enable assertions")

# Compare positive rationals by fixed integer powers, rounding only the initial cut rate upward.
def check(c, q, n):
    assert c > 0 and q > 0 and n >= 0
    assert c.numerator*q.numerator**n < c.denominator*q.denominator**n

Q = F("0.9925")
prices = [
    None, ("0.94", "1.947879"), None, None, None, None,
    ("0.9738", "1.616772"), ("0.9738", "1.620430"),
    ("0.9875", "1.513895"), ("0.997", "1.462754"),
]
for k, m, b, n, extra in [
    (1, 89, F("1.94"), 11, 0),
    (6, 500, 42, 299, 12740),
    (7, 450, 28, 556, 6240),
    (7, 500, 41, 299, 12650),
    (7, 700, 128, 221, 23250),
    (8, 500, 41, 4098, 920),
    (8, 550, 60, 900, 4610),
    (9, 800, 386, 3132, 1900),
    (9, 1000, 1137, 2675, 2750),
]:
    eta, D = map(F,prices[k])
    x = max(Q**k/b,Q**m)
    r = max(eta,eta*D*x)
    if k>1:
        # Linear maximizing problem in (a_l) for the k-1 short waits.
        r=max(r,eta*(D*x+max(1-x/Q**(l-1) for l in range(2,k+1))))
    assert x<Q and D*Q>1
    check(F(b), F(-(-10**12*r.numerator//r.denominator),10**12), n)
    if extra:
        y = eta + F(extra,10**6)
        assert y+Q**m*(eta*D-y/Q)<1
    print("checked cuts",k+1,m)

b,i=F("0.9980472"),F("0.9996")
pb,pi=F("0.723756"),F("0.41")
eta,D=map(F,prices[7])

def test(g,div,eps,cap,gb,bg,ig,bi,f,dn,old):
    z=1/g
    assert Q < b < g < i
    # d(l) changes at 8 and 501, Q z < 1.
    x=max(Q**7*z**8/div,Q**500*z**501)
    # Vertex solutions at no short mass or all eta at a single short length.
    r=max(eta*z,eta*D*x)
    for l in range(2,8):
        r=max(r,eta*(z**l+x*(D-1/Q**(l-1))))
    if old:
        r=max(r,eta*(z**7+x*(D-1/Q)))
    assert r+eps < 1 and z*eta*D+eps < cap
    check(div,g,f)
    pair=div*gb*bg*cap/pb
    triple=div*gb*bi*ig*cap/(pb*pi)
    print("G rate",g,"gap divisor",div,"frequency > 1/"+str(f))
    for (name,c,u,v),(d,n) in zip([
        ("G-B",pair,g,b), ("B-G",pair,i,g), ("I-G-B",triple,i,g),
    ],dn,strict=True):
        assert u>v
        check(c,u,n)
        check(c,v/u,d+1)
        print(name,"within",d,"above 1/"+str(n))

test(F("0.9992"),F(28),F("0.00005"),F("1.58"),
     F("3.844274"),F("1.407255"),F("2.567067"),F("1.332141"),
     4164,[(5026,7250),(14495,14501),(19000,19000)],True)
test(F("0.999119"),F("26.494"),F("0.000001"),F("1.57937"),
     F("3.078345"),F("1.162171"),F("1.949565"),F("1.039627"),
     3718,[(4968,6050),(11078,13328),(14086,16946)],False)
