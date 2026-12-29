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
import domains as D
from domains import anchors
def kind(a,b,c):return D.orbit[(a,*sorted((b,c)))]+20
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
            if f.bit_count()!=1 or b.bit_count()!=2:continue
            a=f.bit_length()-1;d,b=sorted(x for x in B if b>>x&1)
            k=kind(a,d,b);u,w,v=anchors(k)
            images={flip(m,g) for g in mov if g[a]==u and {g[d],g[b]}=={w,v}}
            key=min(images,key=lambda x:tuple(i for i in range(62) if x>>i&1))
            assert key not in out
            out[key]=(k,name)
    return out
def check(k):
    a,d,b=anchors(k);assert kind(a,d,b)==k
    G=[g for g in mov if g[a]==a and {g[d],g[b]}=={d,b}]
    assert len(G)*sum(j==k-20 for j in D.orbit.values())==48
    n,dom,lab=D.one((a,d,b))
    assert n*len(G)==48
    def data(L):
        return [L['sup']]+[L[f'gross{j}'] for j in range(4)]+[L[f'clean{j}'] for j in range(4)]+[L['edgeless']]
    lab=data(lab);classes=data(dom)
    assert lab[0]==comb(38,8)*48//len(G)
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
        iso,=[nums(x[2:]) for x in logs('isolated') if x[:2]==[str(k),t]]
        assert 0<=iso['residual']==iso['gross']-iso['prior']
        gain=allr['all']-old-separated-iso['residual']
        out[t]=dict(supports=l[0],residual_supports=n,full=allr['all'],prior_or_forced=old,further_zero=separated,independent=l[9],isolation=iso["residual"],gain=gain)
        print('kind',k,t,*[y for z in out[t].items() for y in z],flush=True)
    return out
def main():
    row,=[r for r in csv.DictReader(open('../pkg10/ten/proof/remaining.tsv'),delimiter='\t') if (r['shell1'],r['shell2'])==('1','2')]
    prior=logs('../..'+'/trident/proof/reconcile21')
    result={k:check(k) for k in range(20,52)}
    for t,p in [('classes','support_orbits'),('labels','labelled_supports')]:
        assert sum(v[t]['residual_supports'] for v in result.values())==int(row[p])
        assert sum(v[t]['full']-v[t]['prior_or_forced'] for v in result.values())==int(row['remaining_'+t])
        x,=[x for x in prior if x[0]==t]
        current=int(x[x.index('covered')+1]);total=int(x[x.index('of')+1])
        for last in (22,35,51):
            sub=list(range(20,last+1))
            amounts=[sum(result[k][t][name] for k in sub) for name in result[20][t]]
            gain=amounts[-1]
            print('conditional through',last,t,'gross',amounts[2],'gain',gain,'covered',current+gain,'remaining',total-current-gain,'of',total)
    print('PASS mixed census and prior overlap')
if __name__=='__main__':main()
