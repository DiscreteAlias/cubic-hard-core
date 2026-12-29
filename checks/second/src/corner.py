"""Check the replacement by the two vacant neighbors of an occupied inner diagonal."""
from itertools import combinations
from functools import lru_cache
import sys,ast
import jump as J
from rays import L,C,O,Q,encode,pts,decode,named,S,Path,Counter,defaultdict
from sparse import sub,score,add,nil
from both import small
from joint import vscore
assert __debug__
def vacant_targets(key):
    q,r,on,off=key
    inner={t for t in on if L.distance(t)==2}
    outer=tuple(t for t in on if L.distance(t)==3)
    assert len(inner)+len(outer)==len(on) and r==2 and L.distance(q)==3
    assert all(max(map(abs,v))==3 for v in outer)
    rest=tuple(t for t in off if L.distance(t)==3)
    for a,b in combinations(outer,2):
        if sum(i*j for i,j in zip(a,b)):continue
        u,v=[tuple(z//3 for z in y) for y in (a,b)]
        c=tuple(i+j for i,j in zip(u,v))
        if c not in inner:continue
        x,y=[tuple(i+j for i,j in zip(c,t)) for t in (u,v)]
        assert x!=y and not {x,y}.intersection((q,)+on+off)
        move=q,r,outer,tuple(sorted(rest+(x,y)))
        assert len(outer)+len(move[3])==10
        yield min(L.orbit(move))
@lru_cache(None)
def rows():
    pool=J.pool(12)
    raw={J.canon(u):(l,h,k,J.P.status(k,u)=='new') for u,(l,h,k,t) in pool.items() if l>J.base}
    assert len(raw)==482 and sum(len(L.orbit(key)) for key in raw)==22584
    assert len([u for u,(l,h,k,t) in pool.items() if l>J.base])==len(raw)
    fail={key:(Q(float.fromhex(l)),Q(float.fromhex(h)),new) for key,new,l,h in map(ast.literal_eval,Path('proof/failures.txt').read_text().splitlines())}
    assert len(fail)==128 and set(fail)<=set(raw)
    for key,(x,y,new) in fail.items():
        assert raw[key][0:2]==(x,y) and raw[key][3]==new
    return [(k,raw[k],k in fail,tuple(vacant_targets(k))) for k in sorted(raw)]
def needed():
    raw=set()
    for k,d,fail,targets in rows():
        for target in targets:
            m,r,q,w=encode(target)
            assert m.bit_count()==11 and (m&O)==m and w>>q&1 and r==2
            on=w^(1<<q)
            raw.update(on|v for v in small(m^on))
    return raw
def enclose(key,vals):
    m,r,q,w=encode(key)
    x=y=nil
    for v in small(m^w):
        a=vals[v|w];b=vals[(v|w)^(1<<q)]
        f=sub if v.bit_count()%2 else add
        x=f(x,sub(b,a));y=f(y,a)
    return score(x,y)
def emit():
    for m in sorted(needed()):print(m)
@lru_cache(None)
def calc():
    boxes={};required=needed()
    with Path('proof/corner.txt').open() as f:
        for line in f:
            i,*p=map(int,line.split())
            required.remove(i)
            assert len(p)==4 and 0<p[0]<=p[1] and p[2]<=p[3] and max(map(abs,p))<44*10**14
            boxes[i]=tuple(p)
    assert not required
    counts=Counter();records=[];source={};others=Counter()
    for k,(x,y,shape,new),fail,targets in rows():
        source[k]=(x,y)
        if fail:
            assert len(targets)==1 and shape==12 and len(k[2])==3
            u,v=[tuple(z//3 for z in t) for t in k[2] if L.distance(t)==3]
            c,=[t for t in k[2] if L.distance(t)==2]
            e,=[t for t in k[3] if L.distance(t)==2]
            assert c==tuple(a+b for a,b in zip(u,v))
            dot=lambda t,s:sum(a*b for a,b in zip(t,s))
            assert dot(u,v)==0 and sorted([dot(e,u),dot(e,v)])==[0,1] and dot(e,e)==2
        if len(k[2])==3 and targets:
            assert len(targets)==1
        else:assert not fail
        if not targets:others[len(k[2])]+=1
        for t in targets:
            l,h=enclose(t,boxes)
            assert 0<l<=h<1 and (l>y or h<x)
            counts[len(k[2]),fail,l>y]+=1
            if len(k[2])==3:
                assert l>y
                records.append((l-y,h-x,l,h,k,t,fail))
    assert len(records)==386 and sum(v[-1] for v in records)==128
    requests=set();stats=[]
    for label,pop in [('stuck',[v for v in records if v[-1]]),('three',records)]:
        for i,name in [(0,'gain'),(2,'score')]:
            threshold=min(row[i+1] for row in pop)
            sublist=[v for v in pop if v[i]<=threshold]
            for row in sublist:requests.update(row[4:6])
            stats.append((label,name,threshold,sublist))
    return sorted(requests),stats,counts,others,source,records
def other(_):
    out=[]
    for key in calc()[0]:
        m,r,q,w=encode(key)
        out.append(S.rep(q,r,m,w))
    assert len(out)==len(set(out))
    return out
def writeboth():
    import contextlib
    with open('work/cornerprimary.in','w') as f, contextlib.redirect_stdout(f):
        L.request(19,(None,None,calc()[0]))
    with open('work/cornerother.in','w') as f, contextlib.redirect_stdout(f):
        S.emit(19,other)
    print('exact events',len(calc()[0]))
def verify():
    events,stats,counts,others,source,records=calc()
    print('unforced classes',len(source),'single failures',sum(v[-1] for v in records),'prescribed moves tested',sum(counts.values()))
    print('moments',len(needed()),'outer targets',len({t for k,d,f,tg in rows() for t in tg}))
    print('no applicable pair by number of occupations',sorted(others.items()))
    for a in sorted(counts):print('occupations',a[0],'single failure',int(a[1]),'strict gain',int(a[2]),'placements',counts[a])
    assert counts=={(3,False,True):258,(3,True,True):128,(4,False,False):9,(4,False,True):7,(5,False,False):8}
    print('three occupations with prescribed form',len(records),'labels',sum(len(L.orbit(z[4])) for z in records),'distinct targets',len({z[5] for z in records}))
    print('single failures distinct targets',len({z[5] for z in records if z[6]}))
    S.check(19,other,'corner')
    data={}
    for line in Path('proof/cornercounts19.txt').read_text().splitlines():
        i,j,b,n,r=map(int,line.split())
        assert i in L.fields and j in range(len(events)) and b in (0,1) and 0<=r<=n<=L.Z[i] and n>0
        assert (j,b,i) not in data
        data[j,b,i]=n
    second={(j,b,i):n for t,j,b,i,n in (map(int,s.split()) for s in Path('proof/cornersecond19.txt').read_text().splitlines()) if t==19}
    assert data==second
    val={}
    for j,key in enumerate(events):
        pair=tuple(tuple(data[j,b,i] for i in L.fields) for b in (0,1))
        y=vscore(pair)
        assert 0<y<1
        if key in source:assert source[key][0]<=y<=source[key][1]
        else:assert all(z[2]<=y<=z[3] for z in records if z[5]==key)
        val[key]=y
        print('corner candidate',j,*L.bounds(y,36),named(key))
    for label,name,edge,pop in stats:
        scores=[(val[z[5]]-val[z[4]] if name=='gain' else val[z[5]],z[4],z[5]) for z in pop]
        low=min(t[0] for t in scores)
        assert 0<low<=edge
        winners=[(events.index(k),events.index(t)) for y,k,t in scores if y==low]
        print(label,'minimum',name,*L.bounds(low,36),'tested',len(scores),'cases',len(winners),'indices',winners)
    print('PASS prescribed vacancies and single or double improvement')

if __name__=='__main__':
    {'emit':emit,'prepare':writeboth,'verify':verify}[sys.argv[1]]()
