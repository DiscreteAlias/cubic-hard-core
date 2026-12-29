from geometry import *
from pathlib import Path
domains=[(-1, -1, -1), (12, -1, -1), (12, 49, -1), (12, 25, -1), (-1, -1, 3), (-1, -1, 8), (49, -1, 3), (25, -1, 3), (49, -1, 8), (30, -1, 8), (-1, 3, 58), (-1, 3, 21), (-1, 3, 8), (-1, 3, 45), (-1, 3, 24), (-1, 8, 53), (-1, 8, 16), (-1, 8, 35), (-1, 8, 11), (-1, -1, -1), (12, 3, 8), (12, 8, 11), (12, 8, 16), (12, 3, 21), (12, 3, 58), (12, 8, 21), (12, 3, 24), (12, 3, 45), (12, 8, 29), (12, 8, 40), (12, 8, 58), (12, 8, 24), (12, 8, 45), (12, 8, 35), (12, 8, 48), (12, 8, 53), (12, 21, 29), (12, 21, 40), (12, 21, 58), (12, 21, 24), (12, 21, 45), (12, 45, 58), (12, 21, 35), (12, 21, 48), (12, 21, 53), (12, 24, 58), (12, 24, 26), (12, 24, 45), (12, 45, 48), (12, 45, 53), (12, 24, 37), (12, 24, 50)]
def anchors(k):
    assert 20<=k<=51
    return domains[k]
def need(k):
    z=[]
    for m in range(8):
        t=set(v for i,v in enumerate(anchors(k)) if m>>i&1)
        if any(t&N[i] for i in t):continue
        k0,=[j for j,a in enumerate(domains) if j!=19 and any({g[v] for v in t}==set(a)-{-1} for g in mov)]
        z.append(k0)
    return sorted(set(z))
def width(i):return 64 if domains[i][0]<0 else 32
if __name__=="__main__":
    for k in range(20,52):print(k,anchors(k),need(k))
