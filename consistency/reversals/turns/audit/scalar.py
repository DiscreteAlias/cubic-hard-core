"""Rational checks for interpolation, frequency and the three short excursions."""
from fractions import Fraction as F
from itertools import combinations

if not __debug__:
    raise ArithmeticError("enable assertions")

Q = F(9993, 10000)
n = 5268
assert Q**n < F(1, 40) < Q**(n-1)
assert 10**8 * (F(13,20)+F(13,1600)+F(13,4)) * F(200,199)/(32*200**2) < 307
print(f"Interpolation loss below 307 units and frequency above 1/{n}")

# Direct counts on the finite interior, giving the entry vertex weight r.
# Vertex labels are the center v, four children 0,3,2,4 in that order,
# b = Z-Y, three leaves a,c,d of child 3, and an entry w.
def counts(vertices, edges, root, r):
    occupied = total = 0
    for i in range(len(vertices)+1):
        for u in combinations(vertices, i):
            if any(a in u and b in u for a,b in edges):
                continue
            weight = r if "w" in u else 1
            total += weight
            if root in u:
                occupied += weight
    return F(occupied, total)


# Every quantity is rational in r. The denominator of one occupation
# probability is affine. The product sum has at most six such factors.
# Testing 10 values certifies the displayed identities by interpolation.
def verify(r):
    star = "v0324"
    edges = ["v"+i for i in star[1:]]
    interior = star+"bacdw"
    adj = edges + ["3"+i for i in "bacd"] + ["2b"]
    for typ in ("z", "t"):
        ext = adj + ["2w" if typ == "z" else "bw"]
        def p(root, removed=""):
            return counts([i for i in interior if i not in removed], ext, root, r)
        pv = p("v")
        p2 = p("2", "v03")
        p3 = p("3", "v0")
        pb = p("b", "v03c")  # c denotes 2Z
        if typ == "z":
            assert pv == 4*(1+r)/(30+21*r)
            value = pv*(p2+p3*pb*p("2", "v03cb"))
            assert value == 36*(1+r)/((30+21*r)*(26+17*r))
        else:
            assert pv == (2+r)/(15+10*r)
            value = pv*(p2*p("b", "v032")+p3*pb)
            assert value == (1+r)/((3+2*r)*(13+9*r))
    # Only one visible site, with the two touching arms labeled 3 and 2.
    # Detached leaves factor out of both probabilities at the corner.
    def t(root, removed=""):
        return counts([i for i in star+"w" if i not in removed], edges+["3w","2w"], root, r)
    p0 = t("v")
    value = p0*(t("3", "v0")*t("w", "v03")+t("2", "v03")*t("w", "v032"))
    assert p0 == (1+r)/(17+5*r)
    assert value == 3*r/((17+5*r)*(4+r))


for j in range(10):
    verify(F(j, 10))
print("Interior path products verified for all entrance odds")

for i, hi in enumerate((F(7614,59071), F(7614,118210))):
    for r in (F(0),hi):
        p = [4*(1+r)/(30+21*r), (2+r)/(15+10*r)][i]
        t = F(3,20)
        assert p >= F(13,100) and (1-p)*(1+t+t*t/2)>1
floor = F(999,1000)
assert Q>=floor
assert F(13,20)*max(3*F(3,65),5*F(1,39)) < F(1,10)*floor**4
assert F(17,277) > F(6,100)
t = F(96,1000)
assert 1+t+t*t/2 > F(11,10)
c = F(17,16)


def polynomial(r):
    d = 17+5*r
    a = F(17,20)*((1+r)*d+(1+r)**2/2)-F(3,125)*d**2
    return floor**3 * a*(4+r) - 3*c*c*d*(F(8,5)*r+F(7,16)*(1-r*r))


# p(r) is cubic. Subtract a nonnegative multiple of (r-h)^2 (r+2h).
A,B,C,D = [polynomial(F(i)) for i in range(4)]
c3 = (D-3*C+3*B-A)/6
c2 = (C-2*B+A)/2-3*c3
c1 = B-A-c2-c3
h = F(13,32)
assert c3 > 0 and c2 > 0
assert (c1+3*c3*h*h)**2 < 4*c2*(A-2*c3*h**3)
print("Short excursions pass at rewards 3, 5, 17/16")
