"""Exact scalar implications of the direct marked comparisons."""
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

rows={
    1: (9400, 1637818),
    6: (9738, 1416076),
    7: (9738, 1420590),
    8: (9875, 1347260),
    9: (9970, 1311579),
}
for k,(q,d) in rows.items():
    data=Path(__file__).with_name(f"result{k}.log").read_text().splitlines()
    assert data[0].startswith(f"horizon {k}, eta {q}, ")
    assert data[2].startswith(f"direct D {d} slack ")
    assert int(data[2].split()[4])>=0
    assert data[-1]==f"PASS {k}"

def ceil(x):
    return -(-x.numerator//x.denominator)

Q=F(397,400)
for k,m,b,N,threshold in [
    (1,66,"1.63",8,None),
    (6,500,"41",218,991181),
    (7,450,"28.1",263,986855),
    (7,500,"41",219,991077),
    (7,700,"79",203,998056),
    (8,500,"40.6",783,992334),
    (8,550,"59.2",568,994778),
    (9,800,"385.6",2626,999271),
    (9,1000,"716",2521,999838),
]:
    price,d=rows[k]
    eta,D=F(price,10**4),F(d,10**6)
    x=max(Q**k/F(b),Q**m)
    assert F(b)>1 and x<Q and D>1/Q
    r=eta*(max(1,D*x) if k==1 else 1+(D-1/Q)*x)
    # Round up once, then power the rational endpoint exactly.
    upper=ceil(r*10**9)
    assert F(b)*F(upper,10**9)**N<1
    if threshold is not None:
        y=F(threshold,10**6)
        total=(1-Q**(m-1))*y+eta*D*Q**m
        assert total<1
        assert total+(1-Q**(m-1))/10**6>=1
    print(k+1,"through",m,"divisor",b,"factor up in billionths",upper,
          "fraction above",f"1/{N}","cumulative millionths",threshold or "n/a")
