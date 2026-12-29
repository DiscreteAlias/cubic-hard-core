"""All legal assignments of up to two more pins under the nine fixed occupations."""
import sys,math
from collections import Counter,defaultdict
from itertools import combinations,product
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path
import next as X
from next import L,E,q,On
fixed=On+(q,)
order=[tuple(map(int,t.split())) for t in Path('src/order.txt').read_text().splitlines()]
eligible=sorted(set(order)&set(L.W))
other=sorted(set(L.W)-set(fixed))
assert len(other)==52 and len(order)==len(set(order))==173
G=[g for g in L.symmetries if g[q]==q];assert len(G)==8 and all({g[t] for t in fixed}==set(fixed) for g in G)
def canon(A):return min(tuple(sorted(g[t] for t in A)) for g in G)
def legal(A):
    return all(L.distance(v,t)>1 for v,t in combinations(A,2))
queries=sorted({canon(C) for i in range(3) for C in combinations(eligible,i) if legal(C)})
index={t:i for i,t in enumerate(queries)}
def request():
    print(len(order))
    for v in order:print(*v)
    print(10)
    for i,vs in X.S.law().items():
        print(i)
        for v,x in zip(['500','410','320','311','221'],vs):print(*v,x.numerator,x.denominator)
    for j,t in enumerate(queries):
        print(j,len(t))
        for v in t:print(*v)
def read():
    d={}
    for l in Path("proof/cap.txt").read_text().splitlines():
        j,r,i,n=map(int,l.split())
        assert (j,r,i) not in d and r in (0,1) and i in L.fields and j in range(len(queries)) and 0<=n<L.Z[i]
        assert bool(n)==(not r or all(L.distance(v)>1 for v in queries[j]))
        d[j,r,i]=n
    assert len(d)==20*len(queries)
    return d
def key(A,B):return min((tuple(sorted(h[v] for v in A)),tuple(sorted(h[v] for v in B))) for h in G)
def run():
    d=read();laws=X.S.law()
    c={i:1/((1+t[0])*(1+t[1])**4) for i,t in laws.items()}
    # The axial gate and its five terminal neighbors form a separate star when the tip is vacant.
    @lru_cache(None)
    def raw(on,r):
        if not set(on)<=set(eligible) or not legal(on):return (0,)*10
        j=index[canon(on)]
        return tuple(sum(d[j,s,i] for s in range(2) if r==2 or s==r) for i in L.fields)
    def counts(a,b,r):
        res=[0]*10
        for h in range(len(b)+1):
            for t in combinations(b,h):
                res=[m+(-1)**h*n for m,n in zip(res,raw(tuple(sorted(a+t)),r))]
        return res
    C=[{i:u[i]*b[i]/L.Z[i] for i in L.fields} for b in [{i:1+c[i] for i in L.fields},dict.fromkeys(L.fields,1)] for u in [L.w,L.d]]
    K=math.lcm(*(x.denominator for row in C for x in row.values()))
    coeff=[[int(row[i]*K) for i in L.fields] for row in C]
    def score(v):
        p,f,y,d1=[sum(x*b for x,b in zip(v,row)) for row in coeff]
        assert p>y>0
        return Q(f*y-d1*p,p*y)
    print('eligible',len(eligible),'remaining',len(other),'including blocked','moment orbits',len(queries),'counts',len(d))
    for num in range(3):
        parts=defaultdict(lambda:defaultdict(int))
        for supp in combinations(other,num):
            for bits in product((0,1),repeat=num):
                a=tuple(t for t,i in zip(supp,bits) if i)
                b=tuple(t for t,i in zip(supp,bits) if not i)
                for r in range(3):
                    if not legal(fixed+a+((L.origin,) if r==1 else ())):continue
                    parts[r][key(a,b)]+=1
        for r,z in sorted(parts.items()):
            for (a,b),y in z.items():assert y==len({(frozenset(g[t] for t in a),frozenset(g[t] for t in b)) for g in G})
            vals={k:score(counts(*k,r)) for k in z}
            bad=sorted(k for k,y in vals.items() if y<0)
            assert min(vals.values())!=0 and max(vals.values())<1
            print('additional',num+9,'root',r,'classes',len(vals),'labels',sum(z.values()),'negative',len(bad),'negative_labels',sum(z[k] for k in bad))
            for k in [min(vals,key=vals.get),max(vals,key=vals.get)]:print('extremum',*L.bounds(vals[k],25),'on',k[0],'off',k[1])
            for k in bad:print('failure',z[k],*L.bounds(vals[k],32),'on',k[0],'off',k[1])
    for j,virt in enumerate(X.tags()):
        if not set(virt)>=set(On):continue
        m=X.read(j)
        for r in [0,1,2]:
            v=counts(tuple(sorted(set(virt)-set(On))),(),r)
            for i,n in zip(L.fields,v):
                for b in (0,1):
                    a,t=m[i,b]
                    assert (a-t,t,a)[r]==n*(1 if b else 1+c[i])
    print('PASS extra-pin census with the axial query and fixed occupations')
if __name__=='__main__':request() if sys.argv[1]=='request' else run()

