"""Count by fixed support cycles. Check old lists and disjoint increments."""
from pathlib import Path
from hashlib import sha256
from struct import iter_unpack
from functools import lru_cache
from itertools import product
from collections import Counter
from math import comb
import csv
from second import V,mov,norm
assert __debug__ and len(mov)==48
O={i for i,v in enumerate(V) if norm(v)==3}
F={i for i,v in enumerate(V) if norm(v)==1}
B={i for i,v in enumerate(V) if norm(v)==2}
def dist(x,y):return sum(abs(a-b) for a,b in zip(x,y))
def index(x):return V.index(x)
N=[{j for j,v in enumerate(V) if dist(q,v)==1} for q in V]
assert [len(x) for x in [F,B,O]]==[6,18,38]
from itertools import combinations
keys=[(25, 8), (49, 8), (25, 16), (25, 11), (49, 3), (25, 3), (49, 21), (25, 29), (25, 40), (49, 24), (25, 53), (25, 35)]
def anchors(k):return 12,*keys[k-10]
orbit={}
for k in range(10,22):
    a,d,b=anchors(k)
    for g in mov:
        assert orbit.setdefault((frozenset([g[a],g[d]]),g[b]),k)==k
assert set(orbit)=={(frozenset(f),b) for f in combinations(F,2) for b in B}
def kind(a,d,b):return orbit[frozenset([a,d]),b]
def cycles(X,g):
    todo=set(X)
    out=[]
    while todo:
        u=v=min(todo);s=set()
        while v in todo:
            todo.remove(v);s.add(v);v=g[v]
        assert v==u
        out.append(s)
    return out
def nums(z):return dict(zip(z[::2],map(int,z[1::2]),strict=True))
def logs(name):return [s.split() for s in Path(f'proof/{name}.log').read_text().splitlines()]
def saved(name):
    b=Path('../a11geo/'+name+'.idx').read_bytes()
    trace=Path('../pkg10/ten/proof/'+name+'-batches.log').read_text().splitlines()
    n=0
    for t in trace[:-1:2]:
        _,i,size,h=t.split()
        assert n==int(i)
        end=n+int(size)
        assert sha256(b[8*n:8*end]).hexdigest()==h
        n=end
    ans={x for x, in iter_unpack('<Q',b)}
    assert n==len(ans)==len(b)//8
    return ans
def mask(x):return sum(1<<i for i in x)
def flip(m,g):
    v=0
    while m:
        x=m&-m;m-=x
        v|=1<<g[x.bit_length()-1]
    return v
@lru_cache(None)
def oldsets():
    x=saved('replace');y=saved('spread');assert not x&y
    return x,y
@lru_cache(None)
def relevant():
    out={};ff=mask(F);bb=mask(B)
    for name,S in zip(['replace','spread'],oldsets()):
        for m in S:
            f=m&ff;b=m&bb
            if f.bit_count()!=2 or b.bit_count()!=1:continue
            a,d=sorted(x for x in F if f>>x&1);b=b.bit_length()-1
            k=kind(a,d,b);u,w,v=anchors(k)
            images={flip(m,g) for g in mov if {g[a],g[d]}=={u,w} and g[b]==v}
            key=min(images,key=lambda x:tuple(i for i in range(62) if x>>i&1))
            assert key not in out
            out[key]=(k,name)
    return out
def slabs(c,near):
    # number of supports by neighbor cycles, remote cycles and singleton marks
    z=Counter({(0,0,0,0,0):1})
    for C in c:
        e=int(bool(C&near));assert not e or C<=near
        h=len(C);u=int(h==1)
        for (t,i,j,p,q),n in list(z.items()):
            if t+h<=8:z[t+h,i+e,j+1-e,p+u*e,q+u*(1-e)]+=n
    return {(i,j,p,q):n for (t,i,j,p,q),n in z.items() if t==8}
def fixed(c,near,pair):
    # b is the star center. The two first-shell pins can be exchanged.
    adj=sum(C<=near for C in pair)
    sing=sum(C<=near and len(C)==1 for C in pair)
    remote=len(pair)-adj
    out=sum(len(C)==1 for C in pair)-sing
    tot=[0]*10
    for (u,v,h,l),num in slabs(c,near).items():
        # r=0 and free. b vacant, b occupied, or b queried.
        x=u+adj;y=v+remote;s=h+sing;t=l+out
        all0=(s+t)*2**(x+y)//2+t*2**y//2+2**y
        keep0=all0 if not x else (s+1)*2**y+t*2**y//2
        # r=1: both first-shell pins must be vacant, as when querying the root.
        all1=(h+l)*2**(u+v)//2+l*2**v//2+2**v
        all3=2**(u+v)+2**v
        keep3=(1+int(not x))*2**v
        row=[1,all0,all1,all0,all3,keep0,0,keep0,keep3,int(x==0)]
        tot=[a+num*b for a,b in zip(tot,row)]
    return tot
def check(k):
    a,d,b=anchors(k);assert kind(a,d,b)==k
    G=[g for g in mov if {g[a],g[d]}=={a,d} and g[b]==b]
    assert len(G)*sum(j==k for j in orbit.values())==48
    counts=[]
    for g in G:
        counts.append(fixed(cycles(O,g),N[b],cycles({a,d},g)))
        if g==list(range(63)):lab=[v*48//len(G) for v in counts[-1]]
    assert lab[0]==comb(38,8)*48//len(G)
    assert all(sum(v)%len(G)==0 for v in zip(*counts))
    classes=[sum(v)//len(G) for v in zip(*counts)]
    out={}
    for t,l in [('classes',classes),('labels',lab)]:
        allr,=[nums(x[4:]) for x in logs('detach') if x[:4]==['type',str(k),'all',t]]
        for r in range(4):
            z,=[nums(x[5:]) for x in logs('detach') if x[:5]==['type',str(k),'status',str(r),t]]
            assert (z['all'],z['kept'])==(l[1+r],l[5+r]),(k,t,r,z,l)
        assert (l[0],sum(l[1:5]),sum(l[5:9]))==(allr['supports'],allr['all'],allr['kept'])
        n=l[0];old=sum(l[1:5])-sum(l[5:9]);separated=allr['retained_separated']
        for tag in ['replace','spread']:
            key=tag+str(k)
            u,=[nums(x[2:]) for x in logs('prior') if x[:2]==[key,t]]
            part=[m for m,d in relevant().items() if d==(k,tag)]
            p=len(part) if t=='classes' else sum(48//sum(flip(m,g)==m for g in G) for m in part)
            assert u['supports']==p
            n-=p;old+=u['keep'];separated-=u['kept_separated']
        gain=allr['all']-old-separated
        out[t]=dict(supports=l[0],residual_supports=n,full=allr['all'],prior_or_forced=old,further_zero=separated,independent=l[9],gain=gain)
        print('kind',k,t,*[y for z in out[t].items() for y in z],flush=True)
    return out
def main():
    row,=[r for r in csv.DictReader(open('../pkg10/ten/proof/remaining.tsv'),delimiter='\t') if (r['shell1'],r['shell2'])==('2','1')]
    prior=logs('../..'+'/second/proof/reconcile')
    result={k:check(k) for k in range(10,22)}
    for t,p in [('classes','support_orbits'),('labels','labelled_supports')]:
        assert sum(v[t]['residual_supports'] for v in result.values())==int(row[p])
        assert sum(v[t]['full']-v[t]['prior_or_forced'] for v in result.values())==int(row['remaining_'+t])
        x,=[x for x in prior if x[0]==t]
        current=int(x[x.index('covered')+1]);total=int(x[x.index('of')+1])
        for last in (10,15,18,21):
            sub=list(range(10,last+1))
            amounts=[sum(result[k][t][name] for k in sub) for name in result[10][t]]
            gain=amounts[-1]
            print('conditional through',last,t,'gross',amounts[2],'gain',gain,'covered',current+gain,'remaining',total-current-gain,'of',total)
    print('PASS mixed census and prior overlap')
if __name__=='__main__':main()
