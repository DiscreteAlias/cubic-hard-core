"""Proof checker. The input columns are evaluated exactly. No LP solver or floating point."""
from events import *
from collections import Counter
assert __debug__
def verify():
    rows=read()
    D,terms,pl,L=json.loads((base/'dual.json').read_text())
    assert D==10**36 and len(rows)==49 and len(pl)==120
    assert all(y['side'] in (-1,1) for y in rows)
    terms_by_type=Counter((y['type'],y['side']) for y in rows)
    print('rows',sorted(terms_by_type.items()))
    print('largest number of other pins for a projected gate',max(37+len(y['switches']) for y in rows if y['type']=='gate'))
    # Any rational rounded here is within 1/D of its displayed value.
    def convert(ab):
        h,g=features(ab)
        assert len(h)==45 and len(g)==55 and min(g)>0 and max(g)<=100
        return [round(x*D) for x in h],[round(x*D) for x in g]
    r,z=convert(root())
    h,g=zip(*(convert(cols(v)) for v in rows))
    assert len(L)==45 and all(len(x)==49 and all(type(t)==int for t in x) for x in L)
    normL=max(sum(map(abs,x)) for x in L)
    assert normL<10**6*D
    err=0
    for j,x in enumerate(L):
        e=sum(abs((j==i)*D*D-sum(t*a[i] for t,a in zip(x,h))) for i in range(45))
        err=max(err,e+45*sum(map(abs,x)))
    assert 2*err<D**2
    print('inverse norm below 1000000 and defect below 1/2')
    # Because |h m| <= 100 the infinity norm of m is at most 200000000.
    lhs=[[-v*D for v in r] for _ in I]
    cost=[[0]*55 for _ in I]
    radius=[D]*10
    for k,j,t in terms:
        assert type(t)==int and t>0 and k in range(10) and j in range(49)
        s=rows[j]['side']
        radius[k]+=t
        for a in range(45):lhs[k][a]+=s*t*h[j][a]
        if s==1:
            for b in range(55):cost[k][b]+=t*(g[j][b]+1)
    for triple,t in zip(cycles,pl):
        assert type(t)==int
        for k,j,s in directions(*triple):lhs[k][j]+=s*t*D
    defect=max(abs(v)+radius[k] for k in range(10) for v in lhs[k])
    assert defect*10**30<D**2
    # Sum w_k = 1. The total error is at most 45 times the worst defect times ||m||.
    error=45*200000000*defect
    print('positive terms',len(terms),'cyclic coefficients',len(pl),'coefficient residual below 1e-30')
    # Use ordered pairs, including both orders off diagonal. Compare monomials of degree three.
    B=Counter();C=Counter();size=Counter();index={v:j for j,v in enumerate(pairs)}
    for i,j,k in product(range(10),repeat=3):
        key=tuple(sorted((i,j,k)));a=index[tuple(sorted((i,j)))]
        B[key]+=cost[k][a]+error
        C[key]+=(z[a]-1)*D
        size[key]+=1
    assert sorted(B)==triples and min(C.values())>0 and sum(size.values())==1000
    best=max(Q(B[t],C[t]) for t in triples)
    assert best<Q(998409344120371,10**15)<Q(99841,100000)
    print('cubic monomials',len(triples),'maximum ratio below',(best*10**15).__ceil__(),'/ 10^15')
    print('PASS projected family bound strictly below 0.99841')
if __name__=='__main__':verify()

