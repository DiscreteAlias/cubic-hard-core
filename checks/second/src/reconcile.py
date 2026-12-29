"""Reconcile support generation, all trace blocks, direct graph counts, and old coverage."""
from decimal import Decimal
from pathlib import Path
from math import comb
from collections import defaultdict
import sys
import census as C
assert __debug__
def count(X,G):
    a=[0]*10
    for g in G:
        v=[1]+[0]*9
        for orb in C.cycles(X,g):
            d=len(orb)
            for j in range(9,d-1,-1):v[j]+=v[j-d]
        a=[p+q for p,q in zip(a,v)]
    assert all(n%len(G)==0 for n in a)
    return [n//len(G) for n in a]
def group(I):return [g for g in C.mov if all(g[v]==v for v in I)]
def mask(k):
    I=list(C.anchors(k)) if k>=4 else [] if not k else [3 if k==2 else 8]
    b=I[0] if I else -1
    G=[g for g in C.mov if {g[i] for i in I}==set(I)]
    A=C.O-set().union(*(C.N[i] for i in I))
    n=count(A,G);m=count(C.O,G)
    lines=C.logs('masks'+str(k))
    assert lines[0]==f'domain {k} anchor {b} group {len(G)} compatible {len(A)} support_orbits {m[9]} moments {sum(n)}'.split()
    assert lines[1:-1]==[f'size {j} joint {n[j]} unrestricted {m[j]}'.split() for j in range(10)]
    assert lines[-1]==['PASS','prefix','census',str(k)]
    gr=[v for v in C.logs('grid'+str(k) if k>=4 else 'shared') if v[0]==str(k)]
    assert len(gr)==2
    for s,t,width in zip(gr,['masks','vals'],[8,64]):
        assert s[:4]==[str(k),t,str(sum(n)),str(sum(n)*width)]
        assert len(s[4])==64 and int(s[4],16)
    if k<4:
        assert gr==[r for r in C.logs('../../pair/proof/grid'+str(max(k,2))) if r[0]==str(k)]
    else:
        pieces=sorted([p.stem for p in Path('proof').glob(f'part{k}-*.log')],key=lambda x:int(x.split('-')[1]))
        lo=0
        for piece in pieces:
            a=C.logs(piece)
            assert a[0][:3]==['layout',str(k),str(lo)]
            hi=int(a[0][3])
            assert hi>lo and (k==2 or piece==f'part{k}-{lo}-{hi}')
            assert a[-1][:4]==['ready',str(k),str(lo),str(hi)]
            assert [int(x[1]) for x in a if x[0]=='field']==list(range(9))+[37]
            jobs,=[x for x in a if x[0]=='jobs']
            assert int(jobs[1])==hi-lo and jobs[3]==a[0][7]
            assert a[-2][::2]==['max','nonempty']
            assert 0<int(a[-2][1])==int(a[-2][3])<44*10**14
            lo=hi
        assert lo==sum(n)
    return f'table {k} low {sum(n[:8])} images {sum(comb(len(A),j) for j in range(8))} checked {sum(n[8:])}'.split(),n[9]
def review(end):
    assert 4<=end<=12
    tables=dict((k,mask(k)) for k in [0]+list(range(2,end+1)))
    assert 2047*(44*10**14)+3*10**16 < 2**63
    census=C.logs('census')
    def cells(k,t):
        r,=[r for r in census if r[:3]==['kind',str(k),t]]
        return C.nums(r[3:])
    sums=defaultdict(int)
    for k in range(4,end+1):
        a,b=C.anchors(k);G=[g for g in C.mov if {g[a],g[b]}=={a,b}]
        nt=count(C.O,G)[9]
        assert nt==cells(k,'classes')['supports']
        expected=[0,C.shape(a),C.shape(b),k]
        rows=C.logs('sweep'+str(k))
        assert rows[:len(expected)]==[tables[j][0] for j in expected]
        assert rows[len(expected)]==f'full supports {nt} first {a} second {b} group {len(G)}'.split()
        w=rows[len(expected)+1]
        assert w[:7]==f'scalar {k} supports 26 branches 159744 legal'.split() and int(w[7])>0 and w[8]=='match'
        assert all(r[0] in ('progress','retain') for r in rows[len(expected)+2:-2])
        p=[r for r in rows if r[0]=='progress']
        assert len(p)==(nt+262143)//262144
        assert rows[-1][0]=='completed' and rows[-1][1:]==p[-1][1:]
        assert rows[-2][0]=='best_lower' and ({9:.93,10:.93,11:.94}.get(k,.96))<=float.fromhex(rows[-2][1])<1
        prev={}
        for i,r in enumerate(p):
            t=min(nt,(i+1)*262144)
            assert r[1:4]==[str(k),'0',str(t)]
            s=C.nums(r[4:]);assert s['total']==t
            assert not any(s[x] for x in ['rootopen','pending','low','high','fail','with9','calls','prefixes'])
            assert all(0<=prev.get(x,0)<=s[x] for x in s)
            prev=s
        assert s['independent']==(tables[k][1] if k>=4 else 0)
        for t,name,f in [('classes','zero_x48',48),('labels','labels',1)]:
            y,=[r for r in C.logs('detach') if r[:4]==['type',str(k),'all',t]]
            assert C.nums(y[4:])['separated']*f==s[name]
        for name in ['total','independent','zero_x48','labels','peaks']:sums[name]+=s[name]
        print('domain',k,'supports',nt,'independent',s['independent'],'blocks',len(p),'separated',s['zero_x48']//48,'labels',s['labels'],'retained supports',s['peaks'])
    print('supports',sums['total'],'independent',sums['independent'],'separated',sums['zero_x48']//48,'labels',sums['labels'],'retained supports',sums['peaks'])
    for t in ('classes','labels'):
        prior,=[r for r in C.logs('../../pair/proof/reconcile') if r[0]==t]
        current=int(prior[prior.index('covered')+1]);total=int(prior[prior.index('of')+1])
        x={field:sum(cells(k,t)[field] for k in range(4,end+1)) for field in cells(4,t)}
        assert x['full']==sum(x[j] for j in ['prior_or_forced','further_zero','further_isolated','gain'])
        covered=current+x['gain']
        if end in (5,8,12):assert f"conditional through {end} {t} gross {x['full']} gain {x['gain']} covered {covered} remaining {total-covered} of {total}".split() in census
        print(t,*[v for p in x.items() for v in p],'covered',covered,'remaining',total-covered,'of',total,'percent',Decimal(100)*covered/total)
    print('PASS trace and disjoint coverage through',end)
if __name__=='__main__':review(int(sys.argv[1]) if len(sys.argv)>1 else 12)

