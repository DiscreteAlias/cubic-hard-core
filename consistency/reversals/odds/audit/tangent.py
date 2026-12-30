"""Re-evaluate the rational tangents by summing over occupied second-shell masks."""
from fractions import Fraction as Q
from itertools import product
from math import lcm
from pathlib import Path
import sys

def distance(x,y=(0,0,0)):
    return sum(abs(a-b) for a,b in zip(x,y))
def layer(n):
    return {x for x in product(range(-n,n+1),repeat=3) if distance(x)==n}
order=[(0,-1,0),(1,0,0),(0,0,-1),(0,0,1),(0,1,0)]
shell=sorted(layer(2)-{(-2,0,0),(-1,-1,0),(-1,1,0),(-1,0,1)})
mask_sites=[w for w in shell if distance(w,order[-1])==1]
assert mask_sites==[(0,1,-1),(0,1,1),(0,2,0),(1,1,0)]
others=sorted(set(shell)-set(mask_sites))
def touched(sites,w):
    return sum(1<<i for i,a in enumerate(sites) if distance(w,a)==1)

def tangent(row):
    x=[Q(1)]+[Q(k,10**8) for k in row[2:7]]
    kappa,c=[Q(k,10**8) for k in row[-2:]]
    assert min(*x,kappa,c)>0
    ratios=[b/a for a,b in zip(x,x[1:]+[c])]
    pivot=Q(1)
    for r in ratios[2:]:
        pivot=1-Q(8,33)/r/pivot
        assert pivot>0
    slopes=[(a-b)/u for a,b,u in zip(ratios,ratios[1:],x[1:])]
    intercept=c+sum(ratios)-5-sum(a*b for a,b in zip(x[1:],slopes))
    coeff=[intercept,*slopes,-kappa/10**6]
    den=lcm(*(a.denominator for a in coeff))
    values=[int(a*den) for a in coeff]
    assert all(a*den==b for a,b in zip(coeff,values))
    weights=[]
    for free in range(32):  # Free first neighbors for a fixed occupied second shell.
        E=[1<<(free>>i).bit_count() for i in range(6)]
        N=-200206*(1+E[0])+(994072*bool(free&16)-483356*bool(free&8))*(E[0]//2)
        # Pack the exact tangent score and E0 in one integer. E0 stays below 2**40.
        weights.append((sum(a*b for a,b in zip(values,E+[N])) << 40) + E[0])
    return weights,den,c,kappa

def tensor(vec):
    # For each third-shell site, rows index retention, columns nonblocking.
    width=1
    while width<len(vec):
        for start in range(0,len(vec),2*width):
            for i in range(start,start+width):
                j=i+width
                vec[i]+=vec[j]
                vec[j]+=vec[i]
        width*=2

def check(row):
    mask,full=row[:2]
    required=[w for i,w in enumerate(mask_sites) if mask>>i&1]
    assert full==sum(1<<shell.index(w) for w in required)
    outside=sorted(w for w in layer(3) if touched(required,w))
    width=1<<len(outside)
    assert len(outside)+len(required)+len(others)+5<40
    weights,den,c,kappa=tangent(row)
    # For each occupied subset of optional sites, start with the unblocked masks.
    def free_masks(sites):
        entries=[(31,width-1)]
        for w in sites:
            a,b=touched(order,w),touched(outside,w)
            entries.extend([(i&~a,j&~b) for i,j in entries])
        return entries
    forced=free_masks(required)
    by_mask=[[(u&v,weights[i&j]) for j,v in forced] for i,u in free_masks(others)]
    correction=Q(0)
    for F in range(1<<len(others)):
        columns=[0]*width
        M=F
        while True:
            for free,value in by_mask[M]:
                columns[free]+=value
            if M==0:
                break
            M=(M-1)&F
        tensor(columns)
        for packed in columns:
            if packed<0:
                E0=packed%(1<<40)
                correction=max(correction,Q(-(packed>>40),den*E0))
    print('D',mask,'blocks',width*1024,'max deficit',f'{float(correction):.12g}',flush=True)
    assert correction<Q('0.0000000182')
    cap=c+Q('0.26')*correction
    assert cap<Q('0.246485353') and (mask!=15 or cap<Q('0.246324125'))
    assert cap+kappa*Q('0.80162')**5*Q(4000,10**6)<Q('0.24667751')
    return width*1024

def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    root=Path(__file__).resolve().parent.parent
    table=Path(sys.argv[1]) if len(sys.argv)>1 else root/'tables.txt'
    rows=[list(map(int,line.split())) for line in table.read_text().splitlines() if line.strip()]
    assert sorted(r[0] for r in rows)==[a for a in range(16) if a.bit_count()>=2]
    for edge,cap in [('0.80162','0.24667751'),('0.81','0.246324125')]:
        q=Q(edge)
        assert 5-6*q-q**6<0 and 5*q**5*(1-q)/(1+q**5)<Q(cap)
        assert q**5/(1+q**5)<Q('0.26')
    a=Q(1,3)
    c=Q('0.244')
    assert 5*(1-a)<4+a-c and (1-a)*((4+a-c)/5)**5<c
    count=sum(check(row) for row in rows)
    assert count==10747904
    print('certified blocks',count)

if __name__=='__main__':
    main()
