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
H={4:(3,58),5:(3,21),6:(3,8),7:(3,45),8:(3,24),9:(8,53),10:(8,16),11:(8,35),12:(8,11)}
def anchors(k):return H[k]
D={tuple(sorted((g[a],g[b]))):k for k,(a,b) in H.items() for g in mov}
assert set(D)==set(combinations(sorted(B),2))
def kind(a,b):return D[tuple(sorted((a,b)))]
def shape(a):return 2 if 2 in map(abs,V[a]) else 3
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
            if f or b.bit_count()!=2:continue
            a,b=[i for i in sorted(B) if b>>i&1]
            k=kind(a,b);u,v=anchors(k)
            images={flip(m,g) for g in mov if {g[a],g[b]}=={u,v}}
            key=min(images,key=lambda x:tuple(i for i in range(62) if x>>i&1))
            assert key not in out
            out[key]=(k,name)
    return out
def fixed(g,a,b):
    # Two coefficients per outer degree. The second marks a query.
    total=[0]*9
    C=cycles(O,g)
    f=[1]+[0]*9
    for c in C:
        for j in range(9,len(c)-1,-1):f[j]+=f[j-len(c)]
    total[0]=f[9]
    for x,y in product((0,1,2),repeat=2):
        # 0 vacant, 1 occupied, 2 query
        if g[a]!=a and x!=y:continue
        marked=(x==2)+(y==2)
        if marked>1:continue
        on=(N[a] if x==1 else set())|(N[b] if y==1 else set())
        ban=(N[a] if x else set())|(N[b] if y else set())
        for reduced in (False,True):
            A=[1-marked]+[0]*9;Q=[marked]+[0]*9
            for c in C:
                d=len(c)
                occ=not c&(N[a]|N[b] if reduced else ban)
                vac=not reduced or not c&on
                w=int(occ)+int(vac)
                ask=d==1 and not c&on
                for t in range(9,d-1,-1):
                    Q[t]+=w*Q[t-d]+int(ask)*A[t-d]
                    A[t]+=w*A[t-d]
            u=1+4*int(reduced)
            for r in (0,1,2):total[u+r]+=Q[9]
            total[u+3]+=A[9]
    return total
def check(k):
    a,b=anchors(k);assert kind(a,b)==k
    G=[g for g in mov if {g[a],g[b]}=={a,b}]
    assert len(G)==[16,4,2,2,2,8,4,2,2][k-4]
    assert len(G)*sum(kind(x,y)==k for x,y in combinations(B,2))==48
    counts=[];iso=[]
    for g in G:
        c=cycles(O,g)
        counts.append(fixed(g,a,b))
        iso.append(0)
        if g==list(range(63)):lab=[v*48//len(G) for v in counts[-1]];il=iso[-1]*48//len(G)
    assert lab[0]==comb(38,9)*48//len(G)
    assert all(sum(v)%len(G)==0 for v in zip(*counts)) and sum(iso)%len(G)==0
    classes=[sum(v)//len(G) for v in zip(*counts)]
    out={}
    for t,l,i in [('classes',classes,sum(iso)//len(G)),('labels',lab,il)]:
        allr,=[nums(x[4:]) for x in logs('detach') if x[:4]==['type',str(k),'all',t]]
        for r in range(4):
            z,=[nums(x[5:]) for x in logs('detach') if x[:5]==['type',str(k),'status',str(r),t]]
            assert (z['all'],z['kept'])==(l[1+r],l[5+r]),(k,t,r,z,l)
        assert (l[0],sum(l[1:5]),sum(l[5:]))==(allr['supports'],allr['all'],allr['kept'])
        n=l[0];old=sum(l[1:5])-sum(l[5:]);separated=allr['retained_separated']
        for tag in ['replace','spread']:
            key=tag+str(k)
            u,=[nums(x[2:]) for x in logs('prior') if x[:2]==[key,t]]
            e=0
            part=[m for m,d in relevant().items() if d==(k,tag)]
            p=len(part) if t=='classes' else sum(48//sum(flip(m,g)==m for g in G) for m in part)
            assert u['supports']==p
            n-=p;old+=u['keep'];separated-=u['kept_separated'];i-=e
        gain=allr['all']-old-separated-i
        out[t]=dict(supports=l[0],residual_supports=n,full=allr['all'],prior_or_forced=old,further_zero=separated,further_isolated=i,gain=gain)
        print('kind',k,t,*[y for z in out[t].items() for y in z],flush=True)
    return out
def main():
    row,=[r for r in csv.DictReader(open('../pkg10/ten/proof/remaining.tsv'),delimiter='\t') if (r['shell1'],r['shell2'])==('0','2')]
    prior=logs('../..'+'/pair/proof/reconcile')
    result={k:check(k) for k in range(4,13)}
    for t,p in [('classes','support_orbits'),('labels','labelled_supports')]:
        assert sum(v[t]['residual_supports'] for v in result.values())==int(row[p])
        assert sum(v[t]['full']-v[t]['prior_or_forced'] for v in result.values())==int(row['remaining_'+t])
        x,=[x for x in prior if x[0]==t]
        current=int(x[x.index('covered')+1]);total=int(x[x.index('of')+1])
        for last in (5,8,12):
            sub=list(range(4,last+1))
            amounts=[sum(result[k][t][name] for k in sub) for name in result[4][t]]
            gain=amounts[-1]
            print('conditional through',last,t,'gross',amounts[2],'gain',gain,'covered',current+gain,'remaining',total-current-gain,'of',total)
    print('PASS two second-shell census and prior overlap')
if __name__=='__main__':main()
