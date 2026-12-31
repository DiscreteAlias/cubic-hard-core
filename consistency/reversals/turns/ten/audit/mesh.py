"""Reconstruct the probability and message bounds by positive series."""
S = 1 << 100
B = 10**8


def up(n, d):
    return (n+d-1)//d


def node(j):
    # Positive series for exp(j/200). Subsequent term ratios are at most
    # 694/(200*44) < 1/11, so the tail is at most a tenth of term 43.
    low = high = a = b = S
    for k in range(1, 44):
        a = a*j//(200*k)
        b = up(b*j, 200*k)
        low += a
        high += b
    high += up(b, 10)
    p = up(B*S, S+low)
    if (p-1)*(S+high) >= B*S:
        raise ArithmeticError(f"ambiguous probability at {j}")

    # log(1+exp(-s)) = 2 atanh(1/(1+2 exp(s))).
    # All powers are enclosed using positive products.
    a = S*S//(S+2*high)
    b = up(S*S, S+2*low)
    a2, b2 = a*a//S, up(b*b, S)
    low = high = 0
    for k in range(1, 43, 2):
        low += 2*a//k
        high += up(2*b, k)
        a, b = a*a2//S, up(b*b2, S)
    # y <= 1/3, so the omitted series is at most 2 (1/3)^43 (9/8)/43.
    high += up(9*S, 4*43*3**43)
    t = low*B//S
    if high*B >= (t+1)*S:
        raise ArithmeticError(f"ambiguous message at {j}")
    return p, t


if __name__ == "__main__":
    for j in range(695):
        print(*node(j))
