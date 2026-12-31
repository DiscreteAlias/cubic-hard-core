"""Independent finite-record and endpoint arithmetic for the run tests."""
from fractions import Fraction as F

if not __debug__:
    raise ArithmeticError("enable assertions")


def log_bounds(x):
    # Positive log by reciprocal reduction and the atanh power series.
    if x < 1:
        a, b = log_bounds(1/x)
        return -b, -a
    z = (x-1)/(x+1)
    value = 2*sum(z**j/j for j in range(1, 31, 2))
    return value, value + 2*z**31/(31*(1-z*z))


def check(K, theta, delta, Q, denominator):
    # The first two coordinates are the pressure automaton. The last two
    # hold the true run length capped at K+1 and its second-site event.
    m, b = K-1, F(109, 100)
    u, d = theta.numerator, theta.denominator
    pending = [(0, 0, 0, False)]
    seen = set()
    while pending:
        state = pending.pop()
        if state in seen:
            continue
        seen.add(state)
        i, e, length, eligible = state
        assert i == min(length, 2)
        assert e == (max(0, K+1-length) if eligible else 0)
        for kind in range(4):
            # nonfull, full outside, wide-only, narrow
            full = kind != 0
            exact = not full and 2 <= length <= K and eligible
            charged = not full and e > 0
            assert exact == charged
            start = i == 1 and kind >= 2
            continuing = full and i == 2
            f = m if start else max(0, e-1) if continuing else 0
            D = delta if charged else 1
            M1 = F(77, 100) if start and kind == 3 else 1
            M2 = F(709, 1000) if start else b if continuing else 1
            assert D**d * b**(u*(e-f)) <= M1**(d-u)*M2**u
            if full:
                pending.append((min(2, i+1), f, min(K+1, length+1),
                                kind >= 2 if length == 1 else eligible))
            else:
                pending.append((0, f, 0, False))
    assert (2, 0, K+1, True) in seen
    q0, q1 = F(9925, 10000), F(9999, 10000)
    assert (1-theta)*log_bounds(q0)[1]+theta*log_bounds(q1)[1] <= log_bounds(Q)[0]
    assert denominator*log_bounds(Q)[1] < log_bounds(delta)[0]
    # Direct stationary estimate using E>=log(q0)/log(.77) and
    # C log(b) <= log(q1)-E log(.709), where C counts continuations.
    assert F(709,1000)*b**m > 1
    lowerE = log_bounds(q0)[1]/log_bounds(F(77,100))[0]
    correction = (lowerE*log_bounds(F(709,1000))[0]-log_bounds(q1)[1])/(m*log_bounds(b)[0])
    lower = lowerE + correction
    assert lower > F(1, denominator)
    print("K", K, "states", len(seen), "direct frequency above", int(lower*10**9), "in billionths")


check(5, F(323, 324), F(".709179"), F(".9998771"), 2800)
check(6, F(601, 801), F(".723756"), F(".9980472"), 166)
check(7, F(80, 133), F(".732701"), F(".9969446"), 102)
check(8, F(126, 251), F(".738729"), F(".9962079"), 80)

q, delta = F(".9925"), F(".89")
for n, A, y in [(500,F("1.2"),F(".99281")), (500,2,F(".97387")), (800,2,F(".99732"))]:
    # Unfinished-prefix induction assumes the y test at all cut states.
    c = A*q**n-delta*q**(n-1)*y
    eta = y/(1-c)
    assert 0 < c < 1 and 0 < eta < 1
    assert y*(1-eta*delta*q**(n-1))+eta*A*q**n == eta
    print("pair cut", n, "spread", A, "target", y, "bound below", int(eta*10**9)+1, "in billionths")
