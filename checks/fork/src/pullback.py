"""Every first-shell release that lands on one of the 128 previous obstructions."""
from rule import *
from hashlib import sha256
import ast
@lru_cache(None)
def obstacles():
    p=Path('../second/proof/failures.txt')
    d={}
    dest,vals=bank()
    for key,new,a,b in map(ast.literal_eval,p.read_text().splitlines()):
        assert key==min(L.orbit(key)) and len(L.orbit(key))==48
        u=encode(key);m,r,q,w=u
        assert canon(u)==key and direct(u) and m&F==0 and r==2
        assert q in C.O and (w&B).bit_count()==1
        h=dest[m&B];l,t=map(Q,vals[turn(u,h)])
        l=max(l,Q(float.fromhex(a)));t=min(t,Q(float.fromhex(b)))
        assert base<l<=t<1 and key not in d
        d[key]=(l,t)
    assert len(d)==128
    return d
@lru_cache(None)
def parents():
    links=defaultdict(list);old=obstacles();hist=Counter()
    for key in old:
        m,r,q,w=encode(key);assert r==2
        for i in pts(m&O&~(1<<q)):
            for j in C.F:
                for v in range(2):
                    u=(m^(1<<i)^(1<<j),r,q,(w&~(1<<i))|(v<<j))
                    hist['proposed']+=1
                    if v and C.mask(C.N[j])&u[3]:
                        hist['illegal']+=1;continue
                    hist['legal']+=1
                    if not direct(u):
                        hist['forced']+=1;continue
                    hist['unforced']+=1
                    cut=canon(u)
                    anchors=list(pts(m&B))
                    k=C.kind(j,*anchors)
                    links[k,cut].append((key,i,j,v))
    assert hist['proposed']==128*96 and hist['legal']==hist['forced']+hist['unforced']
    return links,hist
def readk(k):
    links,hist=parents()
    aliases={}
    for k0,key in links:
        if k!=k0:continue
        v=encode(key)
        for g in C.mov:
            if C.flip(v[0]&I,g)==C.mask(C.anchors(k)):
                u=turn(v,g)
                assert aliases.setdefault(u,key)==key
    obs={};tails={}
    for u,ky in aliases.items():
        if u not in P.stream(k):continue
        a,b=map(Q,P.stream(k)[u])
        add(obs,ky,a,b)
    assert {v for v in obs}<={v for v in aliases.values()}
    seen={(ky,v[0]) for v,ky in aliases.items() if v in P.stream(k)}
    assert set(aliases.values())=={key for j,key in links if j==k}
    for u,key in aliases.items():
        if key in obs and obs[key][0]>=Q(P.cutoff(k)) and (key,u[0]) in seen:
            assert u in P.stream(k)
    return obs
def study(ks):
    links,hist=parents();old=obstacles()
    print('census irrespective of score',sorted(hist.items()),'parents',len(links),'child classes',len({x[0] for z in links.values() for x in z}))
    print('parent degrees',sorted(Counter(map(len,links.values())).items()))
    print('old source table',sha256(Path('../second/proof/failures.txt').read_bytes()).hexdigest())
    keep={};high={};above={};images=Counter();cross=Counter();nframe=Counter()
    for k in ks:
        if not any(j==k for j,ky in links):continue
        onthreshold={canon(u):(u,l,h,G,z) for u,(l,h,G,z) in source(k).items()}
        rows=readk(k)
        sub={ky:z for (k1,ky),z in links.items() if k1==k}
        if sub:print('type',k,'parents',len(sub),'meet screen',len(rows),'high',len(set(sub)&set(onthreshold)))
        for ky,targets in sub.items():
            l,h=rows.get(ky,(Q(0),Q(P.cutoff(k))))
            if ky in onthreshold:
                u,l,h,G,z=onthreshold[ky];assert l>base
                high[ky]=k,l,h
                children=[]
                for a,i,b,c,d,e in z:
                    if a not in C.F or not c:continue
                    v=(u[0]^(1<<a)^(1<<i),u[1],u[2],(u[3]&~(1<<a))|(b<<i))
                    if canon(v) in old:children.append((canon(v),d,e))
                for ch,i,j,v in targets:
                    if old[ch][0]>h:assert any(b[0]==ch for b in children)
                for name,option in [('B0clean',options['B0clean']),('B',options['B']),('any',options['any'])]:
                    opt=[(d,e) for a,i,b,c,d,e in z if option(a,i,b,c)]
                    if any(d>0 for d,e in opt):nframe[name]+=1
                    elif opt:nframe[name+'?']+=1
                if children and any(d>0 for ch,d,e in children):nframe['strict to previous']+=1
                if children:nframe['possible to previous']+=1
            else:assert h<base or ky in rows
            keep[ky]=(k,l,h)
            for ch,i,j,v in targets:
                x,y=old[ch]
                compare='improve' if x>h else 'lose' if y<l else 'uncertain'
                cross[compare]+=1
                if ky in high:cross['high '+compare]+=1;above[ch]=1
                images[ch]+=1
        P.stream.cache_clear();P.classes.cache_clear()
    print('all evaluated',len(keep),'parents',sum(len(L.orbit(ky)) for ky in keep),'labels','old addressed',len(images))
    print('high',len(high),'labels',sum(len(L.orbit(ky)) for ky in high),'old reached',len(above),'escape and arrival',sorted(nframe.items()))
    print('arc counts',sorted(cross.items()))
    if keep:
        lo=max(l for k,l,h in keep.values())
        for ky,(k,l,h) in sorted(keep.items()):
            if h>=lo and lo>Q(.952):print('peak',k,*L.bounds(l,16)[:1],L.bounds(h,16)[1],ky)
    if len(ks)==32:
        assert len(keep)==len(links)
        for ch in old:assert images[ch]
    print('PASS first-shell preimages',len(ks))
if __name__=='__main__':study(range(20,int(sys.argv[1])+1))
