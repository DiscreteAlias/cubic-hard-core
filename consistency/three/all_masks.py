"""Independent subset and order checks for all possible three-shell deletions."""
from certify import *
assert __debug__
def rows(file):
    out=dict(map(int,l.split()) for l in Path(file).read_text().splitlines())
    assert set(out)==set(orbits.values())-{0}
    assert all(0<w<=10**8 for w in out.values())
    return out
A,B=map(rows,sys.argv[3:5])
assert 1 in A # filled except for any one missing neighbour
C=[0,1715730,2117852,2299808,2403682,2470880]
for d in range(1,6):
    assert critical_test(d,Fraction(C[d],10**7))
on_bands(5,Fraction(1,5),Fraction(12,100),Fraction(36,100))

n=edge=0
levels=[0]*6
for m in A:
    H=unpack(m)+[v]
    bits=(~m)&63
    assert bits.bit_count()<=5
    U=[sum(bit.get(displace(y,a),0) for y in H) for a in ball[:6]]
    extra=[[bit.get(displace(b,a),0) for b in ball[:6]] for a in ball[:6]]
    ca={0:0}
    cb={0:0}
    for y in range(1,64):
        if y&~bits:continue
        n+=1
        u=[]
        t=[]
        for i in range(6):
            if not (1<<i)&y:continue
            edge+=1
            e=U[i]+sum(extra[i][k] for k in range(6) if ((bits^y)>>k)&1)
            key=orbits[e]
            u.append(A[key]+ca[y^(1<<i)])
            t.append(B[key]+cb[y^(1<<i)])
        ca[y],cb[y]=max(u),min(t)
        k=y.bit_count()
        levels[k]+=1
        for w,x,c,r,f in [(A,ca,2000000,991,1102),(B,cb,2000000,989,1100)]:
            assert (C[k] if k<5 or m.bit_count()<=(4 if w is A else 7) else c)*x[y]<10*r**2*w[m]
            assert C[k]*x[y]<10*f**2*w[m]
assert edge==600564-6*32
assert 991**11*1102<1000**12
assert 989**9*1100<1000**10
print("integer bounds verified, nonroot templates",len(A),"subsets",n,"edges",edge,"subsets by degree",levels)
print("fixed-order (four holes) 0.991/1.102, adaptive (seven holes) 0.989/1.100")
