#!/usr/bin/env python3
"""Exact reconstruction from integer counts, with full signed-permutation orbits."""
from fractions import Fraction as F
from itertools import permutations,product
from pathlib import Path
from collections import defaultdict
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'seven/extensions'))
from prepare import read
import sys

origin=(0,0,0)
X,Y,Z=(3,0,0),(0,3,0),(0,0,3)
on=[(-3,0,0),(0,-3,0)]
a=[(-2,-1,0),(-2,0,-1),(-2,0,1)]
b=a+[(0,-2,-1),(0,-2,1)]
families=[((2,1,0),on,a+[(-1,-2,0),(1,-2,0),(1,2,0),X]),
          ((1,2,0),on,b+[Y,(2,1,0)]),
          ((2,1,0),on,b+[(1,2,0),X])]
def distance(v,w=origin):return sum(abs(i-j) for i,j in zip(v,w))
window=[v for v in product(range(-3,4),repeat=3) if distance(v)<=3]
symmetries=[{v:tuple(s[j]*v[p[j]] for j in range(3)) for v in window}
            for p in permutations(range(3)) for s in product((-1,1), repeat=3)]
def images(q,on,off):
    return {(g[q],tuple(sorted(g[v] for v in on)),tuple(sorted(g[v] for v in off))) for g in symmetries}
def coord(v):return ','.join(map(str,v))
def coords(vs):return '/'.join(map(coord,vs))
def show(q,on,off):return (coord(q),coords(on),coords(off))
def bounds(x,n=24):
    scaled=x*10**n
    lo=scaled.numerator//scaled.denominator
    hi=lo+(scaled!=lo)
    def fmt(k):return ('-' if k<0 else '')+str(abs(k)//10**n)+'.'+str(abs(k)%10**n).zfill(n)
    return fmt(lo),fmt(hi)
def dot(u,v):return sum(u[i]*v[i] for i in u)
def reconstruct(weights,counts):
    w,d={},{}
    for i,_,wi,di in read(weights):w[i],d[i]=wi,di
    assert sum(w.values())==1 and min(w.values())>=0
    n,m={},{}
    for row in Path(counts).read_text().splitlines():
        i,f,b,t,*xs=map(int,row.split())
        key=(i,f,b)
        assert len(xs)==63 and key not in n and 0<=min(xs)<=max(xs)<=t and t>0
        n[key],m[key]=t,dict(zip(window,xs))
        if f==-1:
            assert b==-1
            for v in window:assert m[key][v]==m[key][tuple(sorted(map(abs,v),reverse=True))]
        else:
            q,on,off=families[f]
            assert m[key][q]==b*t
            for v in on:assert m[key][v]==t
            for v in off:assert not m[key][v]
            for v in window:
                if any(distance(v,u)==1 for u in on+([q] if b else [])):assert not m[key][v]
    assert len(n)==(2*len(families)+1)*len(w)
    totals={i:n[i,-1,-1] for i in w}
    froot={i:F(m[i,-1,-1][origin],totals[i]) for i in w}
    p=dot(w,froot)
    a,b=[i for i in d if d[i] is None]
    assert froot[a]>froot[b]
    rest=p-sum(x for x in d.values() if x is not None)
    occ=p-sum(x*froot[i] for i,x in d.items() if x is not None)
    d[a]=(occ-froot[b]*rest)/(froot[a]-froot[b])
    d[b]=rest-d[a]
    assert sum(d.values())==p==dot(d,froot)
    assert all(abs(d[i])<=67*w[i] for i in w)
    def law(f,branch,v,x):
        y={}
        for i in w:
            key=(i,f,branch)
            num=n[key] if v is None else (m[key][v] if x else n[key]-m[key][v])
            y[i]=F(num,totals[i])
        return y
    return w,d,p,froot,law
def check(weights,counts):
    w,d,p,froot,law=reconstruct(weights,counts)
    print('root',*bounds(p,36))
    records={};orbit_data={};orbits=defaultdict(list);bad=set()
    for f,(q,on,off) in enumerate(families):
        assert distance(q)==3
        def response(v=None,x=None):
            ys=[law(f,b,v,x) for b in (0,1)]
            for y in ys:assert min(y.values())>0
            return tuple(dot(d,y)/dot(w,y) for y in ys)
        s0,s1=response()
        print('family',f,'nine-pin',*bounds(s0-s1,36))
        for v in window:
            if v in on+off+[q,origin]:continue
            for x in (0,1):
                legal=not x or all(distance(v,u)>1 for u in on+[q])
                if not legal:
                    assert not any(law(f,1,v,x).values())
                    continue
                s0,s1=response(v,x)
                rho=s0-s1
                key=(f,v,x)
                orbit=images(q,on+([v] if x else []),off+([] if x else [v]))
                rep=min(orbit)
                if rep in orbit_data:assert orbit_data[rep]==(orbit,rho)
                orbit_data[rep]=orbit,rho
                orbits[rep].append(key)
                records[key]=(rep,rho,s0,s1)
                if not 0<=rho<=1:bad.add(rep)
    largest=max(records,key=lambda key:records[key][1])
    smallest=min(records,key=lambda key:records[key][1])
    def summarize(title,selected):
        rs={records[k][0] for k in selected}
        labels={im for r in rs for im in orbit_data[r][0]}
        assert sum(len(orbit_data[r][0]) for r in rs)==len(labels)
        failed=rs&bad
        print(title,'placements',len(selected),'orbits',len(rs),'labels',len(labels),
              'failed',sum(records[k][0] in bad for k in selected),len(failed),sum(len(orbit_data[r][0]) for r in failed))
    for f in range(len(families)):summarize(f,[k for k in records if k[0]==f])
    summarize('all',list(records))
    for title,key in (('min',smallest),('max',largest)):
        rep,rho,s0,s1=records[key]
        print(title,key,*bounds(rho,45),'branch 0',*bounds(s0,36),'branch 1',*bounds(s1,36))
    with open('placements.tsv','w') as file:
        def row(*args):print(*args,sep='\t',file=file)
        row('family','site','spin','orbit','labels','rho_lo','rho_hi','out_of_range')
        for (f,v,x),(rep,rho,s0,s1) in records.items():
            row(f,coord(v),x,sorted(orbits).index(rep),len(orbit_data[rep][0]),*bounds(rho),int(rep in bad))
    with open('failures.tsv','w') as file,open('images.tsv','w') as details:
        print('orbit','labels','source_placements','rho_lo','rho_hi','query','occupied','vacant',sep='\t',file=file)
        print('orbit','query','occupied','vacant',sep='\t',file=details)
        for rep in sorted(bad,key=lambda r:-orbit_data[r][1]):
            orbit,rho=orbit_data[rep]
            idx=sorted(orbits).index(rep)
            src=' '.join(f'{f}@{coord(v)}={x}' for f,v,x in orbits[rep])
            print(idx,len(orbit),src,*bounds(rho),*show(*rep),sep='\t',file=file)
            for image in sorted(orbit):print(idx,*show(*image),sep='\t',file=details)
    with open('strongest.txt','w') as file:
        rep,rho,s0,s1=records[largest]
        for k,x in [('root',p),('score0',s0),('score1',s1),('response',rho),('half_excess',(rho-1)/2)]:
            print(k,x,file=file)
if __name__=='__main__':check(*sys.argv[1:])
