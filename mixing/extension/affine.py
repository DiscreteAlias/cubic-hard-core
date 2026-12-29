"""Independent verification of three scalar implications without logarithms."""
from fractions import Fraction as Q
from math import factorial
assert __debug__
D=Q(374,100)
alpha=Q(511,10**7)
beta=Q(315,10**8)
def exp_partial(t,m):
    # Horner evaluation of sum_{i=0}^m t^i/i!
    y=1
    for j in range(m,0,-1):
        y=1+t*y/j
    return y
def prove(j):
    x=Q(j,1000)
    y=x+Q(1,1000)
    left=exp_partial(x,8)
    right=exp_partial(y,8)+y**9/factorial(9)/(1-y/10)
    a=1-1/left
    b=min(Q(1,2),1-1/right)
    assert 0<a<b
    # Find by monotone search a nonnegative rational s with exp(s)*(exp(x)-1) >= V.
    lo=-1
    hi=4*10**6
    while hi-lo>1:
        mid=(lo+hi)//2
        if exp_partial(Q(mid,10**6),22)*(left-1)>=V:
            hi=mid
        else:
            lo=mid
    s=Q(hi,10**6)
    assert s>=0 and exp_partial(s,22)*(left-1)>=V
    curvature=(1-a)*(21+D*(4+1/a))
    curvature=min(curvature,(1-a)*(4+D*Q(1001,1000))/a)
    before=Q(1,10**6)+(180-curvature)/8000000-D*b*(V-U)/U
    after=before+alpha*(x-b*s)+beta*(1-5*b)
    assert after>Q(6,10**8)
    return after,j
for low, high, target in [
    ('0.972', '0.97770048', '0.977722'),
    ('0.97770048', '0.9782', '0.9782215'),
    ('0.97770048', '0.9784', '0.9784215'),
]:
    L,U,V=map(Q,(low, high, target))
    assert U*(1+U)**5>L*(1+V)**5 and V<U*(1+U/(1+V)**5)
    gap,j=min(prove(j) for j in range(30,683))
    print("Independent exponent-only test, all 653 cells. Worst cell",j)
    print("Minimum rational slack",gap,"or",float(gap))
    print("Verified scalar implication from",low,high,"margin > 0.00000006 through",target)
