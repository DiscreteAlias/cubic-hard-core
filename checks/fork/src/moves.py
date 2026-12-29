"""Audit releases to the third shell with the same exterior, query, other pins and root status."""
from collections import Counter,defaultdict
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import sys
import census as C, leaders as L, second as S, peaks as P
from joint import stripped,vscore
assert __debug__
F=C.mask(C.F);B=C.mask(C.B);O=C.mask(C.O);I=F|B
TIPS={i for i in C.O if 3 in map(abs,C.V[i])}
base=Q(97,100);goal=Q(49,50)
def pts(m):
    while m:
        s=m&-m
        yield s.bit_length()-1
        m^=s
def decode(u):
    m,r,q,w=u
    return C.V[q],r,tuple(C.V[i] for i in pts(w&~(1<<q))),tuple(C.V[i] for i in pts(m^w))
def encode(key):
    q,r,on,off=key
    w=C.mask(C.index(v) for v in set(on+(q,))-{L.origin})
    return w|C.mask(C.index(v) for v in off),r,C.index(q),w
def direct(u):
    m,r,q,w=u
    assert 0<=w<=m<1<<62 and not w&~m and m.bit_count()==11
    assert (q==62 and r==3) or (w>>q&1 and r<3 and q!=62)
    on=w|((r in (1,3))<<62)
    assert all(not C.mask(C.N[i])&on for i in pts(on))
    return all(not C.mask(C.N[i])&(m^w) for i in pts(on&~(1<<q)))
def turn(u,g):return C.flip(u[0],g),u[1],g[u[2]],C.flip(u[3],g)
@lru_cache(None)
def canon(u):return min(L.orbit(decode(u)))
def add(d,u,l,h):
    a,b=d.get(u,(0,1));l=max(l,a);h=min(h,b)
    assert 0<l<=h<1
    d[u]=l,h
@lru_cache(None)
def bank():
    dest={};D={}
    for family,n,cut in [('pair',8,.97),('second',13,.97)]:
        assert Q(cut)<base and Path(f'../{family}/candidate/weights.txt').read_bytes()==Path('candidate/weights.txt').read_bytes()
        for k in range(2 if family=='pair' else 4,n):
            root=Path('..',family,'proof')
            rows=(root/f'sweep{k}.log').read_text().splitlines()
            last=rows[-1].split();assert last[:3]==['completed',str(k),'0']
            t=C.nums(last[4:]);assert not any(t[s] for s in ['pending','low','high','fail'])
            x,=[r.split() for r in rows if r.startswith('full supports')]
            pair=(1<<int(x[4]))|(1<<int(x[6]));assert bool(pair&F)==(family=="pair")
            for g in C.mov:
                y=C.flip(pair,g)
                if y not in dest:dest[y]=next(s for s in C.mov if C.flip(y,s)==pair)
                else:assert C.flip(y,dest[y])==pair
            G=[g for g in C.mov if C.flip(pair,g)==pair]
            seen=set();held={r[7:] for r in rows if r.startswith('retain ')}
            from hashlib import sha256
            path=Path('proof')/f'{family}{k}.txt'
            row,=[x for x in C.logs('prune') if x[:2]==[family,str(k)]]
            assert int(row[3])==t['peaks'] and sha256(path.read_bytes()).hexdigest()==row[-1]
            for r in path.read_text().splitlines():
                held.discard(r)
                z=r.split();u=tuple(map(int,z[:4]));seen.add(u[0]);l,h=map(float.fromhex,z[4:])
                assert u[0]&I==pair and 0<l<=h<1 and h>=cut
                if h<base:continue
                direct(u)
                for g in G:add(D,turn(u,g),l,h)
            assert all(float.fromhex(s.split()[-1])<.97 for s in held)
    assert len(dest)==153+6*18
    return dest,D
def propose(u):
    m,r,q,w=u
    dest,D=bank()
    for a in pts(m&I&~(1<<q)):
        g=dest[(m&I)^(1<<a)]
        reduced=turn((m^(1<<a),r,q,w&~(1<<a)),g)
        for j in pts(O&~m):
            bit=1<<g[j]
            for v in (0,1):
                t=(reduced[0]|bit,r,reduced[2],reduced[3]|(v*bit))
                if t not in D:continue
                l,h=D[t]
                yield (a,j,v),t,Q(l),Q(h)
@lru_cache(None)
def possible(k):
    d={}
    G=[g for g in C.mov if {g[i] for i in C.anchors(k)}==set(C.anchors(k))]
    for u,(l,h) in P.stream(k).items():
        if h<base:continue
        assert u[0]&I==C.mask(C.anchors(k))
        assert direct(u)==(P.status(k,u)!='forced')
        key=min(turn(u,g) for g in G if C.flip(u[0],g)==u[0])
        add(d,key,l,h)
    return {u:(Q(l),Q(h)) for u,(l,h) in d.items()}
def shape(u):
    m,r,q,w=u
    on=w&~(1<<q)
    return r,tuple(sorted(map(abs,C.V[q]),reverse=True)),(on&F).bit_count(),(on&B).bit_count(),sum(t in TIPS for t in pts(on)),sum(t in C.O-TIPS for t in pts(on))
def pilot(end):
    for k in range(20,end+1):
        allrows=possible(k)
        rows={u:(a,b,list(propose(u))) for u,(a,b) in allrows.items() if direct(u)}
        print('domain',k,'possible',len(allrows),'unforced',len(rows),'upper',float(max([0]+[s[1] for s in rows.values()])),flush=True)
        for cut in [goal,base]:
            sub={u:s for u,s in rows.items() if s[1]>=cut}
            if not sub:continue
            bad={u:s for u,s in sub.items() if not any(t[2]>s[1] for t in s[2])}
            print('threshold',float(cut),'possible',len(sub),'border',sum(a<=cut for a,b,t in sub.values()),'not strict',len(bad),'hard',sum(not any(y>=a for _,_,x,y in t) for a,b,t in bad.values()),'types',Counter(map(shape,sub)).most_common(8),flush=True)
            if bad:
                u=max(bad,key=lambda v:bad[v][1])
                print('example',float(bad[u][0]),decode(u),'highest',float(max([base]+[z[3] for z in bad[u][2]])),flush=True)
if __name__=='__main__':pilot(int(sys.argv[1]))

