"""One physical source and all its descendant occurrences."""
from fractions import Fraction as F
from math import isqrt
from functools import cache

if not __debug__:
    raise RuntimeError("enable assertions")
orders = ('04231', '02431', '20431', '03241', '03421')
gamma = F(11153, 10000)
eps = F(1, 16)
neg = lambda x: tuple(-a for a in x)
add = lambda x, y: tuple(a+b for a, b in zip(x, y))


def adjacent(x, y):
    return sum(abs(a-b) for a, b in zip(x, y)) == 1


@cache
def partition(g):
    if not g:
        return 1
    v = min(g)
    return partition(g-{v}) + partition(frozenset(x for x in g-{v} if not adjacent(x, v)))


def build(g, v, f, last):
    assert v in g
    p = 1-F(partition(g-{v}), partition(g))
    x, y, z = f
    directions = x, y, neg(y), z, neg(z)
    edges = {}
    h = g-{v}
    q = F(1)
    for ch in orders[last]:
        a = int(ch)
        u = add(v, directions[a])
        if u not in h:
            continue
        t = f
        if a:
            w = z if a <= 2 else y
            if (32262998 >> (5*last+a)) & 1:
                w = neg(w)
            t = directions[a], x, w
        edges[a] = build(h, u, t, a)
        q *= 1-edges[a][1]
        h = h-{u}
    assert q == p/(1-p)
    return v, p, edges, last


def marks(tree):
    _, _, e, l = tree
    out = set()
    exits = [x for _, _, offspring, _ in e.values() for x, *_ in offspring.values()]
    if not l or len(e) != 4 or len(exits) < 9 or len(set(exits)) < 6:
        return out
    for j, (_, _, children, _) in e.items():
        if j == 0 or len(children) > 3:
            continue
        if len(children) == 3 and ((j == 1 and 0 in children) or (j == 3 and 3 in children)):
            continue
        for k, (x, *_) in children.items():
            if exits.count(x) == 2:
                out.add((j, k))
    return out


def outgoing(tree, pending=frozenset()):
    if not tree[2]:
        return eps
    return sum(t[1]*(gamma if j in pending else 1) for j, t in tree[2].items())


def terms(tree, pending=frozenset(), w=F(1), depth=0):
    pairs = marks(tree)
    for j, child in tree[2].items():
        if j in pending:
            yield depth+1, w*tree[1]*child[1], outgoing(child)
        else:
            new = {k for i, k in pairs if i == j}
            yield from terms(child, new, w*tree[1], depth+1)


def rootbounds(x):
    m = 10**10
    a = isqrt(int(x*m*m))
    return F(a, m), F(a+1, m)


v = (1, 1, -1)
frame = ((0,-1,0), (0,0,-1), (-1,0,0))
sites = {v, (1,0,-1), (1,1,-2), (0,1,-1), (2,1,-1),
         (2,0,-1), (1,-1,-1), (1,0,-2), (0,1,-2), (-1,1,-1), (2,1,0)}
tree = build(frozenset(sites), v, frame, 3)
assert tree[1] == F(32, 109)
assert {j: t[1] for j, t in tree[2].items()} == {
    0: F(12, 77), 3: F(3, 13), 4: F(1, 5), 1: F(1, 5)}
pairs = marks(tree)
print("Marks", sorted(pairs))
B = C = F(0)
for j, t in tree[2].items():
    z = outgoing(t, {k for i,k in pairs if i == j})
    B += t[1]*z
    C += t[1]*rootbounds(z/outgoing(tree))[1]
print("B", B, "fresh one-step upper in billionths", int(C*10**9)+1)
ret = list(terms(tree))
low = sum(w*rootbounds(a/outgoing(tree))[0] for _, w, a in ret)/tree[1]
high = sum(w*rootbounds(a/outgoing(tree))[1] for _, w, a in ret)/tree[1]
print("First-completion lengths", [n for n, _, _ in ret])
print("R h / h in billionths", int(low*10**9), int(high*10**9)+1)
assert B < 1 and C < 1 and high < 1
