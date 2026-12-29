from certify import *
from math import isqrt
Z={t:z for k,t,z in (map(int,l.split()) for l in Path(sys.argv[3]).read_text().splitlines()) if k==20}
assert len(Z)==32 and set(Z)==set(range(32))
p=Fraction(Z[31],Z[0]+Z[31])
assert Fraction(216,1000)<p<Fraction(217,1000)
print('mask 1, S5 orbits 023 and 122, exact p',p,'decimal',float(p))
def lower(q):
    assert q>0
    return isqrt((q.numerator*10**24)//q.denominator)
for name,bound in zip(sys.argv[4:],[1000,1000],strict=True):
    W={s:w for s,w,*_ in (map(int,l.split()) for l in Path(name).read_text().splitlines())}
    direct=W
    W={}
    def get(m):
        if m not in W:
            x=m
            while x:
                if x in orbits:W[m]=min(W.get(m,10**9),direct[orbits[x]])
                x=(x-1)&m
        return W[m]
    k=0
    low=10**30
    for order in permutations(range(5)):
        H=unpack(1)+[v]
        flags=acc=0
        for i in order:
            a=ball[i+1]
            child=orbits[sum(bit.get(displace(y,a),0) for y in H)]
            after=flags|(1<<i)
            q=1-Fraction(Z[after],Z[flags])
            assert 0<q<=Fraction(1,2)
            acc+=lower(p*q*get(child)/get(1))
            flags=after
            H.append(a)
        low=min(low,acc)
        k+=1
    print(Path(name).name,'all',k,'orders, minimum ratio >=',low,'/ 10^12')
    assert k==120 and low>bound*10**9
