"""Compare exact winning scores across types. Normalize away redundant fixed vacancies."""
import peaks as P
from peaks import C,L,Q,Path,sys
def vscore(pair):
    t=[]
    for row in pair:
        v={i:Q(n,L.Z[i]) for i,n in zip(L.fields,row,strict=True)}
        t.append(L.dot(L.d,v)/L.dot(L.w,v))
    return t[0]-t[1]
from collections import Counter
def stripped(key):
    q,r,on,off=key
    fixed=on+((L.origin,) if r==1 else ())
    left=tuple(y for y in off if all(L.distance(x,y)>1 for x in fixed))
    return min(L.orbit((q,r,on,left)))
def get(k):
    rows=P.classes(k)
    data=list(rows[0]);sources=rows[1]
    if not data:return
    cells={(j,b,i):n for i,j,b,n,t in (map(int,s.split()) for s in Path(f'proof/counts{k}.txt').read_text().splitlines())}
    saved=Path(f'proof/peaks{k}.log').read_text().splitlines()
    for j,key in enumerate(data):
        pair=tuple(tuple(cells[j,b,i] for i in L.fields) for b in (0,1))
        y=(-1)**(1+L.distance(key[0]))*vscore(pair)
        assert f"candidate {j} {sources[key]} {len(L.orbit(key))} "+' '.join(L.bounds(y,36)) in saved
        yield k,j,key,sources[key],y,pair
def report(end):
    rows=[];screened=0
    for k in range(20,end+1):
        rows.extend(get(k));screened+=len(P.stream(k))
        P.stream.cache_clear();P.classes.cache_clear()
    assert len(rows)==len({t[2] for t in rows})
    print('exact candidates',len(rows),'integer branch counts per counter',20*len(rows))
    for tier in ('full','new','unforced'):
        pool=[t for t in rows if tier=='full' or t[3]=='new' or (tier=='unforced' and t[3]!='forced')]
        top=max(t[4] for t in pool);assert max(Q(P.cutoff(i)) for i in range(20,end+1))<top<1
        winners=[t for t in pool if t[4]==top]
        groups={}
        for k,j,key,status,value,pair in winners:
            f=stripped(key)
            assert groups.setdefault(f,pair)==pair
            print(tier,'type',k,'local',j,'origin',status,'images',len(L.orbit(key)),'reduced',f)
        print(tier,'maximum',*L.bounds(top,36),'classes',len(winners),'images',sum(len(L.orbit(t[2])) for t in winners),'reduced classes',len(groups),'reduced labels',sum(len(L.orbit(f)) for f in groups))
        print(tier,'margin to one',*L.bounds(1-top,24))
    print('screened',screened)
    above=Counter()
    for k in range(20,end+1):
        w,=[z.split() for z in Path(f'proof/peaks{k}.log').read_text().splitlines() if z.startswith('above .99')]
        above['classes']+=int(w[2]);above['labels']+=int(w[4])
    print('above 0.99',above['classes'],'classes',above['labels'],'labels')
    print('PASS combined maxima',end)
if __name__=='__main__':report(int(sys.argv[1]))

