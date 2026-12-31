"""Rebuild the complete-turn census by following four moves in fixed coordinates."""
from collections import Counter, defaultdict
from itertools import product


if not __debug__:
    raise SystemExit('Enable assertions')
# Per-arm upper bounds in millionths. See box.py for the scalar proof.
caps = ((31250,), (171573,191356), (211786,224487,236204),
        (229981,239541,248389,256498), (240369,), (247088,))
order = [[int(t) for t in s] for s in ('04231','02431','20431','03241','03421')]
axes = ((1,0,0),(0,1,0),(0,0,1))
origin = (0,0,0)


def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))


def minus(x):
    return tuple(-t for t in x)


def exits(basis):
    x,y,z = basis
    return (x,y,minus(y),z,minus(z))


def rotate(basis,i,j):
    if not j:
        return basis
    last = basis[1+(j<3)]
    return (exits(basis)[j],basis[0],minus(last) if (32262998>>(5*i+j))&1 else last)


def forward(word):
    pos, basis, gone = origin, axes, set()
    for i,j in zip(word,word[1:]):
        e = exits(basis)
        dest = plus(pos,e[j])
        if dest in gone:
            return None
        gone.add(pos)
        gone.add(plus(pos,minus(basis[0])))
        for k in order[i]:
            if k==j:
                break
            gone.add(plus(pos,e[k]))
        pos,basis = dest,rotate(basis,i,j)
    # Pull all earlier deletions into the final frame after the forward walk.
    offsets = [plus(g,minus(pos)) for g in gone]
    return {tuple(sum(a*b for a,b in zip(offset,v)) for v in basis)
            for offset in offsets}


def classify(arms, sites, marked):
    # Verify every charged exit is shared and paid on both arms.
    for m,j in enumerate(arms):
        for k in arms[m+1:]:
            x = sites[k][0]
            if x in marked[j] and x in marked[k]:
                if (len(marked[j]),len(marked[k])) == (2,3):
                    return 0
                if (len(marked[j]),len(marked[k])) == (3,2):
                    return 1
    for m,j in enumerate(arms):
        if len(marked[j])!=3:
            continue
        later = [k for k in arms[m+1:] if len(marked[k])==2]
        if (len(later)==2 and len({sites[k][1] for k in later})==2
            and all(sites[k][0] not in marked[k] and sites[k][1] in marked[j]
                    and sites[k][1] in marked[k] for k in later)):
            return 2
    raise ArithmeticError("uncovered profile")


def census():
    D = exits(axes)
    forbidden = defaultdict(set)
    for word in product(range(5),repeat=5):
        i = word[-1]
        if not i:
            continue
        gone = forward(word)
        if gone is None:
            continue
        for h in range(5):
            if not any(D[j] in gone for j in range(5) if j!=h):
                forbidden[i,h].add(frozenset(gone))
    kinds, cuts, paths = Counter(), Counter(), Counter()
    critical = ((3,2),(3,2),(3,3),(5,0))
    max_count = total = 0
    for (i,h), gone_sets in forbidden.items():
        arms = [j for j in order[i] if j!=h]
        shell = {j: [plus(D[j],v) for v in exits(rotate(axes,i,j))] for j in arms}
        cells = set().union(*shell.values())
        available = {frozenset(cells-gone) for gone in gone_sets}
        tops = [t for t in available if not any(t<u for u in available)]
        max_count += len(tops)
        bits = {x: 1<<b for b,x in enumerate(sorted(cells))}
        mask = {j:sum(bits[x] for x in shell[j]) for j in arms}
        shared = {j:sum(bits[x] for x in shell[j] if any(x in shell[k] for k in arms if k!=j)) for j in arms}
        seen = set()
        for top in tops:
            full = sum(bits[x] for x in top)
            y = full
            while True:
                if y not in seen:
                    seen.add(y)
                    d = {j: (mask[j]&y).bit_count() for j in arms}
                    s = sum(d.values())
                    if s>=9 and y.bit_count()>=6:
                        paid = {}
                        for j in arms:
                            forbidden3 = ((j==1 and bits[shell[j][0]]&y) or
                                          (j==3 and bits[shell[j][3]]&y))
                            eligible = j and (d[j]<3 or (d[j]==3 and not forbidden3))
                            paid[j] = (shared[j]&y) if eligible else 0
                        if any(paid.values()):
                            key = tuple(sorted((d[j],paid[j].bit_count()) for j in arms))
                            kinds[key]+=1
                            paths[s]+=1
                            if key==critical:
                                sites = {j:[shell[j][k] for k in order[j] if bits[shell[j][k]]&y]
                                         for j in arms}
                                marked = {j:{x for x in sites[j] if bits[x]&paid[j]} for j in arms}
                                cuts[classify(arms,sites,marked)]+=1
                if y==0:
                    break
                y = (y-1)&full
        total += len(seen)
    best = max(sum(caps[d][r] for d,r in k) for k in kinds if k!=critical)
    assert (max_count,total,len(kinds),sum(kinds.values()))==(21,204800,547,114969)
    assert kinds[critical]==25 and cuts=={0:20,1:2,2:3} and best==999063
    assert 4*max(row[0] for row in caps)<999982
    print('maximal masks',max_count,'shells',total,'profiles',len(kinds),'paid',sum(kinds.values()))
    print('paths',sorted(paths.items()),'cuts',sorted(cuts.items()),'other cap',best)


if __name__=='__main__':
    census()
