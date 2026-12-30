"""Integer enclosures for p=1/(1+exp(s)), t=-log(1-p), s=j/200."""
if not __debug__:
    raise ArithmeticError("enable assertions")

B = 10**30
D = 10**8


def up(n, d):
    return -(-n // d)


def gridpoint(j):
    # Enclose exp(-s/16) by alternating truncations, then square four times.
    assert 0 <= j <= 694 and j < 3200
    n = d = 1
    for k in range(1, 24):
        n = (3200*k)*n-j**k if k % 2 else (3200*k)*n+j**k
        d *= 3200*k
    L = B*n//d
    U = up(B*(3200*24*n+j**24), 3200*24*d)
    for _ in range(4):
        L, U = L*L//B, up(U*U, B)
    assert 0 < L <= U <= B
    p, q = B*L//(B+L), up(B*U, B+U)
    assert 0 < p <= q <= B//2
    # Sum p^k/k. For p <= 1/2 the tail is at most 2^(-m)/(m+1).
    m = 74
    l = h = 0
    a = b = B
    for k in range(1, m+1):
        a, b = a*p//B, up(b*q, B)
        l += a//k
        h += up(b, k)
    h += up(B, 2**m*(m+1))
    pu, tl = up(q*D, B), l*D//B
    assert pu*B >= q*D and tl*B <= l*D <= h*D <= (tl+1)*B
    if j == 0:
        assert (tl+1) <= 69314800  # log 2
    return pu, tl


if __name__ == "__main__":
    # log(33/32) = -log(1-1/33) > 1/33 + 1/(2*33^2) + 1/(3*33^3).
    assert (6*33**2+3*33+2)*D > 3076800*(6*33**3)
    assert 5*69314800 <= 347000000
    for j in range(695):
        print(*gridpoint(j))
