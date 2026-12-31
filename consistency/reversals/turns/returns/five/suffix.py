"""Independent short-history checks for consecutive full occurrences."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("enable assertions")

geometry = run_path(str(Path(__file__).with_name("square.py")))
children = geometry["children"]
symbols = range(5)
# A full ball about the oldest nonroot vertex with its parent removed.
ball = frozenset(v for v in product(range(-5, 6), repeat=3)
                 if sum(map(abs, v)) <= 5 and v != (-1, 0, 0))


def profile(word):
    state = (ball, (0, 0, 0), (1, 2, 3), word[0])
    for i in word[1:]:
        state = dict(children(state)).get(i)
        if state is None:
            return None
    arms = dict(children(state))
    if len(arms) != 5:
        return None
    # Each independent subset of the shell blocks a mask of arms.
    contact, active = {}, set()
    for i, c in arms.items():
        exits = list(children(c))
        if len(exits) == 5:
            active.add(i)
        for _, d in exits:
            contact[d[1]] = contact.get(d[1], 0) | (1 << i)
    counts = Counter({0: 1})
    for b in contact.values():
        new = counts.copy()
        for a, n in counts.items():
            new[a | b] += n
        counts = new
    deleted = 0
    lower = []
    for i in arms:
        # With a fixed blocked set, each other free arm contributes a factor two.
        total = sum(n << (5 - (a | deleted).bit_count()) for a, n in counts.items())
        free = sum(n << (5 - (a | deleted).bit_count())
                   for a, n in counts.items() if not a & (1 << i))
        p = Q(free, 2*total)
        assert Q(1, 33) <= p <= Q(1, 2)
        if i not in active:
            assert p >= Q(1, 17)
        lower.append((i, p))
        deleted |= 1 << i
    return active, dict(lower)


def histories(depth):
    words = list(product(symbols, repeat=depth))
    if depth == 4:
        # Keep the actual shorter initial word, starting with symbol zero.
        for h in range(3):
            words.extend((0,) + v for v in product(symbols, repeat=h))
    info = {}
    for word in words:
        r = profile(word)
        if r is not None:
            info[word] = r
    if depth == 4:
        assert Counter(map(len, info)) == {1: 1, 2: 5, 3: 13, 4: 325}
    else:
        assert len(info) == 25
    return info


S = 10**11
HIGH = 1 + isqrt(S*S//2)


def box(info, depth, tilt, key, weights):
    word, full = key
    active, lower = info[word]
    a = []
    for i in symbols:
        nxt = (word + (i,))[-depth:]
        w = 0
        if i in active:
            w = (3 if full and tilt else 2) * weights[nxt, True]
        if tilt:
            w = max(w, 2*weights[nxt, False])
        a.append(w)
    if full:
        return a, [isqrt(int(lower[i]*S*S)) for i in symbols]
    return sorted(a)[1:], [0]*4


def proposal(a, lo, target=None):
    # All coefficients are doubled. A one-dimensional search suggests a
    # tangent and a new weight, both of which will be checked separately.
    left, right = 0, sum(a)+1
    base = S**(2*len(a))
    while right-left > 1:
        z = (left+right)//2
        y = [max(t, min(HIGH, 2*c*S//(z+isqrt(z*z+4*c*c)))) for c, t in zip(a, lo)]
        q = prod(S*S-v*v for v in y)
        h = sum(c*v for c, v in zip(a, y))
        go_right = h*base > z*S*(base+q) if target is None else (
            z*z*q*(q+base) < (2*target*base)**2)
        if go_right:
            left = z
        else:
            right = z
    return isqrt(h*h*q//(S*S*(base+q))), y


def verify(a, lo, weight, rate):
    _, trial = proposal(a, lo, weight*rate)
    y = [Q(j, S) for j in trial]
    assert all(0 <= z < 1 for z in y)
    m2 = 1 + 1/prod(1-z*z for z in y)
    upper = Q(1 + isqrt(int(m2*S*S)), S)
    assert upper**2 >= m2
    target = rate*Q(weight, S)
    # Multiply the supporting plane by M(y). All derivatives are now
    # rational. Round M(y) up just on the nonnegative linear objective.
    slack = target*m2
    for c, z, t in zip(a, y, lo):
        if not c:
            assert z > Q(24, 100)
        b = Q(c, 2*S)
        g = (m2-1)*z/(1-z*z)
        slack += min(target*g*(x-z) - upper*b*x for x in (Q(t, S), Q(HIGH, S)))
    assert slack > 0
    return slack


def check(depth, tilt, rate):
    info = histories(depth)
    flags = (False, True) if tilt else (True,)
    weights = {(word, f): S for word in info for f in flags}
    for _ in range(24):
        raw = {k: proposal(*box(info, depth, tilt, k, weights))[0] for k in weights}
        unit = raw[(0,)*depth, True]
        weights = {k: S*z//unit for k, z in raw.items()}
    assert all(2*S//5 < z < 2*S for z in weights.values())
    gap = min(verify(*box(info, depth, tilt, k, weights), w, rate)
              for k, w in weights.items())
    print("Depth", depth, "tilt", tilt, "rows", len(weights), "rate", rate,
          "minimum scaled slack in trillionths", int(gap*10**12))
    if not tilt:
        print("Possible full arms", sorted(Counter(len(a) for a, _ in info.values()).items()))


if __name__ == "__main__":
    check(2, False, Q(817765, 10**6))
    check(2, True, Q(135465, 10**5))
    check(4, False, Q(79836, 10**5))
    assert Q(135465, 10**5)**1000 < Q(3, 2)**749
    assert Q(24, 100)**2 * 48**2 > 4*33
