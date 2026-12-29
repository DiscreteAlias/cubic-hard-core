"""Check the identification dichotomy on *all* legal zero-, one- and two-pin tests."""
from identity import *
from collections import defaultdict
def verify():
    world=sorted(set(L.window)|G); n=len(world)
    assert n==129 and len(W)==38 and len(G)==66
    pts={p:1<<i for i,p in enumerate(world)}
    def mask(S):return sum(pts[t] for t in S)
    neighbors={q:mask({v for v in world if norm(v,q)==1}) for q in world}
    allg=mask(G);wall=mask(W)
    @lru_cache(None)
    def union(g):
        if g==0:return 0
        x=g&-g
        return union(g-x)|(neighbors[world[x.bit_length()-1]]&wall)
    def members(b):
        while b:
            t=b&-b;b^=t;yield t
    def rep(q,on):return min(tuple(sorted(g[v] for v in on)) for g in cubics(q))
    hits={};tot=0;ident=0
    for q in sorted({label(y) for y in G}):
        k=sum(label(y)==q for y in G)
        counts=Counter()
        for s in (0,1,2):
            for t in combinations((y for y in world if y!=q),s):
                for x in product((0,1),repeat=s):
                    E={p for p,b in zip(t,x) if b}
                    M=mask(E)|pts[q]
                    if any(M&neighbors[p] for p in E):continue
                    counts['legal'+str(s)]+=1
                    A=(M&allg);J=mask(t)&allg&~M
                    F=allg&~J
                    for p in E:F&=~neighbors[p]
                    assert F&A==A
                    def branch(h):
                        ok=not h&J and h&(A^pts[q])==A^pts[q]
                        if not ok:return -1
                        return int(bool(h&pts[q]))
                    assert branch(F)==1
                    K=union(F)
                    witness=None
                    for v in members(A|J):
                        if union(F^v)==K:witness=F^v;break
                    if witness is not None:
                        assert union(witness)==union(F) and branch(witness)!=1 and not K&M&wall
                        counts['collision'+str(s)]+=1
                        continue
                    assert q==(2,1,1) and s==2 and E==set(t) and E<=W
                    counts['determined']+=1
                    hits[q,rep(q,E)]=hits.get((q,rep(q,E)),0)+k
        print(q,'direction count',k,'one direction',sorted(counts.items()))
        tot+=k*sum(counts['legal'+str(s)] for s in (0,1,2));ident+=k*counts['determined']
    expected={(q,a):z for q,a,x,z in representatives() if len(a)<=2}
    assert hits==expected and ident==96
    print('all orientations legal',tot,'identified',ident,'with explicit collisions',tot-ident)
    print('PASS every assignment up to two other pins anywhere on B4')
if __name__=='__main__':verify()
