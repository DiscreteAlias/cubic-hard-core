"""Rational checks for clipping, gap tilts and the optional volume estimate."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError('enable assertions')


def exp_bounds(x):
    assert 0 <= x <= 4
    s = a = F(1)
    for j in range(1, 41):
        a *= x / j
        s += a
    return s, s + a*x/41/(1-x/42)


q = F(99929867, 10**8)
ell = F(5814540, 2**23)
assert exp_bounds(ell)[0] > 2
assert 58*F(946, 1000) > 54
assert exp_bounds(F(60, 1000))[1] < F(17, 16)
top = [0, 51082563, 58778667, 63598877, 66329422, 67787971]
mid = [0, 18026183, 34330598, 48507393, 55450127, 59360571]
for d in range(1, 6):
    v = F(2**d, 1+2**d)
    assert exp_bounds(F(top[d], 10**8))[0] > 1+v
    assert exp_bounds(F(mid[d], 10**8))[0] > 1+v**3*min(v, F(8, 9))
for t, s in [(35, 3334), (40, 3198), (45, 3078), (50, 2970),
             (55, 2872), (60, 2783), (70, 2620), (80, 2480)]:
    # t_actual <= t/1000 implies sum(t_children) >= s/1000.
    assert (exp_bounds(F(t, 1000))[1]-1)*exp_bounds(F(s, 1000))[1] < 1
A = F(546, 10)
B = F(45782, 10**6)
assert 1/A <= B and 40*A*B < 100
tail = 100*q**20001
assert tail < F(81, 10**6)
assert F(9963+36, 10000)+tail < 1
print("Support constants and tail beyond 20000 PASS")

# The same terminal proposal appears in all horizon rows.
rows = [
    (16, 9462, 198, 17500, 951846538),
    (17, 9495, 213, 17500, 955142578),
    (18, 9527, 229, 19500, 957760301),
    (19, 9558, 247, 21000, 960495555),
    (20, 9589, 268, 22500, 963279445),
    (21, 9617, 290, 24000, 965802850),
    (22, 9645, 315, 28000, 968014262),
    (23, 9672, 344, 30500, 970423945),
    (24, 9701, 381, 34500, 972948156),
    (25, 9731, 429, 35000, 975905499),
    (26, 9761, 488, 44500, 978305025),
    (27, 9795, 578, 51500, 981403976),
    (28, 9846, 791, 73000, 985942274),
    (29, 9963, 3726, 350500, 996579365),
]
for m, rate, a, b, tilt in rows:
    assert 9460 <= rate < 10000 and 0 < tilt < 10**9
    assert F(rate, 10000)+max(100*q**(m+1)/b, tail) <= F(tilt, 10**9)
    assert b*tilt**a < 10**(9*a)
    print(f"gaps {m+1} to 20000: fraction > 1/{a}, frequency > 1/{5258*a}")

# Optional all-length estimate for untrimmed physical returns.
n = 5258
volume = 1+2*n+2*n*(n+1)*(2*n+1)//3
assert 40*q**n < 1
assert F(1+volume, 2)+F(65, 100)*33*10**6/6 < 97*10**9
assert 1+F(33, 4)*(volume-1)+F(65, 100)*10**6/3 < 16*10**11
print("Cubic volume constants PASS")
