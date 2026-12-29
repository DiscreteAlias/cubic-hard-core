"""Compare the precommitted recipes with all allowed destinations."""
import rule as R
from rule import *
new5=((-2,-1,0),(-2,0,-1),(-2,0,1),(-2,1,0),(-1,-2,0))
def warm(ks):
    for k in ks:
        source(k)
        P.stream.cache_clear()
        P.classes.cache_clear()
        possible.cache_clear()
        prepare.cache_clear()
        canon.cache_clear()
def recipe(ks,cut,loc,use,detail=False):
    D=set(map(C.index,loc));support=options[use]
    n=m=0;hard=set();miss=set();fail=uncertain=0;low=Q(1);images=0
    for k in ks:
        for u,(l,h,G,z) in source(k).items():
            if h<cut:continue
            assert l>cut
            n+=1;images+=size(u)
            for g in G:
                m+=1
                opt=[(a,i,b,c,d,e) for a,i,b,c,d,e in z if support(a,i,b,c) and g[i] in D]
                if not opt:
                    hard.add((k,u));fail+=1
                    if detail:print('excluded',k,decode(turn(u,g)),L.bounds(l,16)[0],L.bounds(h,16)[1])
                elif not any(d>0 for a,i,b,c,d,e in opt):
                    miss.add((k,u));uncertain+=1
                    if detail:print('unresolved',k,decode(turn(u,g)),L.bounds(l,16)[0],L.bounds(h,16)[1])
                else:low=min(low,max(y[-2] for y in opt))
    print('rule',str(cut),len(loc),use,'classes',n,'labels',images,'frames',m,'missed classes',len(hard),'uncertain classes',len(miss-hard),'missed frames',fail,'uncertain frames',uncertain,'min certified margin among successful frames',L.bounds(low,17)[0] if m>fail+uncertain else '-')
def section(name,ks):
    if not ks:return
    print('group',name,list(ks))
    warm(ks)
    for cut in (goal,base):
        recipe(ks,cut,pilot,'B',name=='both')
        for d in ('B0clean','B','any'):recipe(ks,cut,new5,d)
        for d in ('B0clean','B0','B','F','any0','clean','any'):trial(ks,cut,d,solve=False)
        for k in ks:
            for u,(l,h,G,z) in source(k).items():
                if h<cut or z:continue
                print('obstruction',k,decode(u),L.bounds(l,16)[0],L.bounds(h,16)[1],size(u))
def run(ks):
    print('previous six',pilot,'adjacency five',new5)
    for tag,sub in [('both',[k for k in ks if k<=22]),('one',[k for k in ks if 23<=k<=35]),('neither',[k for k in ks if k>=36]),('prospective',[k for k in ks if k>22 and k!=24]),('combined',ks)]:section(tag,sub)
    print('PASS common lists',list(ks))
if __name__=='__main__':
    ks=list(map(int,sys.argv[1:]));run(ks if len(ks)>1 else list(range(20,ks[0]+1)))
