"""Classify every single outward improvement needed at the two chosen levels.
Compute minimum destination sets that work in every normalized query frame."""
from threshold import *
import io,contextlib
@lru_cache(None)
def source(k):
    with contextlib.redirect_stdout(io.StringIO()):values=read(k)
    req,moves=prepare(k)
    def refined(u,l,h):
        if req and canon(u) in values:return (values[canon(u)],)*2
        return l,h
    out={}
    for u,cands in moves.items():
        l,h=refined(u,*possible(k)[u])
        if h<base:continue
        assert l>base
        frame=tuple(sorted(map(abs,C.V[u[2]]),reverse=True))
        frames=[g for g in C.mov if C.V[g[u[2]]]==frame]
        assert frames
        z=[]
        for (a,i,b),v,s,t in cands:
            x,y=refined(v,s,t)
            if y<=l:continue
            direct(v)
            z.append((a,i,b,direct(v),x-h,y-l))
        out[u]=(l,h,frames,z)
    P.stream.cache_clear();P.classes.cache_clear();possible.cache_clear();prepare.cache_clear();canon.cache_clear()
    return out
def shrink(family):
    kept=[]
    for s in sorted(set(family),key=lambda s:(len(s),tuple(sorted(s)))):
        if not any(z<=s for z in kept):kept.append(s)
    return tuple(kept)
def cover(family):
    # All minimum transversals. The first uncovered set supplies a mandatory choice.
    A=shrink(family)
    if any(not a for a in A):return []
    @lru_cache(None)
    def go(remaining):
        if not remaining:return (frozenset(),)
        row=A[remaining[0]]
        best=39;sol=set()
        for v in sorted(row):
            left=tuple(i for i in remaining if v not in A[i])
            for c in go(left):
                if len(c)+1<best:best=len(c)+1;sol.clear()
                if len(c)+1==best:sol.add(c|{v})
        return tuple(sol)
    return sorted(tuple(sorted(t)) for t in go(tuple(range(len(A)))))
options={'B0':lambda a,i,b,c:a in C.B and not b,'F0':lambda a,i,b,c:a in C.F and not b,'F':lambda a,i,b,c:a in C.F,'B0clean':lambda a,i,b,c:a in C.B and not b and c,
    'any0':lambda a,i,b,c:not b,'B':lambda a,i,b,c:a in C.B,'clean':lambda a,i,b,c:c,'any':lambda a,i,b,c:True}
def trial(ks,t,which,solve=True,emit=True):
    use=options[which]
    yes=[];maybe=[]
    lower=1;bad=[];missing=[];classes=0;frames=0
    for k in ks:
        for u,(l,h,G,z) in source(k).items():
            if h<t:continue
            assert l>t
            classes+=1;frames+=len(G)
            opt=[(i,d) for a,i,b,c,d,e in z if use(a,i,b,c)]
            if not opt:bad.append((l,k,u))
            low=max([Q(0)]+[d for i,d in opt])
            if low==0:missing.append((l,k,u))
            lower=min(lower,low)
            for g in G:
                yes.append(frozenset(g[i] for i,d in opt if d>0))
                maybe.append(frozenset(g[i] for i,d in opt))
    if emit:print('trial',str(t),which,'classes',classes,'frames',frames,'no',len(bad),'uncertain',len(missing)-len(bad),'margin',L.bounds(lower,16)[0])
    if bad and emit:
        l,k,u=max(bad);print('strict failure example upper candidate',k,L.bounds(l,18)[0],u)
    if solve and not bad and classes:
        by=cover(yes);bm=cover(maybe)
        assert bm
        if emit:print('list',which,'certified',len(by),len(by[0]) if by else -1,'possible',len(bm),len(bm[0]),'agree',by==bm)
        if by:
            pick=by[0]
            floor=1
            for k in ks:
                for u,(l,h,G,z) in source(k).items():
                    if h<t:continue
                    for g in G:
                        floor=min(floor,max(d for a,i,b,c,d,e in z if g[i] in pick and use(a,i,b,c)))
            assert floor>0
            if emit:print('prescription',which,tuple(C.V[v] for v in pick),L.bounds(floor,18)[0])
        return by,bm
def detail(ks):
    for t in (goal,base):
        for label in options:trial(ks,t,label)
pilot=((-3,0,0),(-2,-1,0),(-2,0,1),(-2,1,0),(0,-3,0),(0,0,-3))
def test(ks,t):
    dest=set(map(C.index,pilot))
    missing=failed=frames=classes=0
    for k in ks:
        for u,(l,h,G,z) in source(k).items():
            if h<t:continue
            assert l>t
            classes+=1;frames+=len(G)
            if any(not any(g[i] in dest and a in C.B and d>0 for a,i,b,c,d,e in z) for g in G):missing+=1
            if any(not any(g[i] in dest and a in C.B for a,i,b,c,d,e in z) for g in G):failed+=1
    print('six destinations',str(t),'classes',classes,'frames',frames,'failed',failed,'uncertain',missing-failed)
def audit(end):
    print('six destinations',pilot)
    for t in (goal,base):
        test(range(20,23),t)
        test(range(23,end+1),t)
    for k in range(20,end+1):
        print('geometry',k)
        for t in (goal,base):
            for label in ('B0','B','any0','any'):trial([k],t,label,solve=False)
    print('all placements')
    detail(range(20,end+1))
    print('PASS normalized moves through',end)
if __name__=='__main__':audit(int(sys.argv[1]))
