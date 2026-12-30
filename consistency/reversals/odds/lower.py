"""Six conditional blocks nearly attaining each of the two bounds."""
from fractions import Fraction as F
from checkcap import table, at_A, touch, others, bits

if not __debug__:
    raise RuntimeError("assertions required")


def block(pattern, column):
    fixed = at_A[pattern]
    ext = bits([v for v in touch if v & fixed])
    j, t = divmod(column, len(ext))
    free = fixed | others[j]
    rows = [table[free & ~s] for i, s in enumerate(ext) if i & t == i]
    v = [sum(z) for z in zip(*rows)]
    return [F(k, v[0]) for k in v]


def test(pattern, columns, weights, target):
    vectors = [block(pattern, j) for j in columns]
    # Set the potential exactly to zero by modifying one weight.
    w = list(map(F, weights))
    w[0] = -sum(a*v[6] for a,v in zip(w[1:], vectors[1:]))/vectors[0][6]
    assert min(w) > 0
    e = [sum(a*b for a,b in zip(row,w)) / sum(w) for row in zip(*vectors)]
    assert e[0] == 1 and e[6] == 0
    score = e[5]/(1+e[5])*sum(1-e[j+1]/e[j] for j in range(5))
    print("Pattern", pattern, "coefficient above", target, float(score))
    assert score > F(target)


test(11, [306167,1047552,777727,304119,371703,777719],
     [0,262967859,114951723,337989695,46926217,119805755], "0.2464853")
test(15, [1224687,1478639,1216495,4190340,3110895,978927],
     [0,64747290,329829544,228738665,222996860,99831370], "0.2463241")
