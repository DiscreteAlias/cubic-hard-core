"""Check the archived output without rebuilding the large moment arrays."""
import sys,contextlib,io,hashlib
from pathlib import Path
from fractions import Fraction as Q
import budget,controls,global_bound,peaks as P,joint,census as C,reconcile as R,spot,threshold as H,moves,run as driver
from sample import fields,blocks,ball,norm,o
import leaders as L
assert __debug__
def run(name,fn,*args):
    with contextlib.redirect_stdout(io.StringIO()) as fp:fn(*args)
    assert fp.getvalue()==Path(f'proof/{name}.log').read_text(),name
    print('reproduced',name,flush=True)
def sample(end):
    tot,marg=spot.read(0);root,rem=spot.read(1)
    assert all(root[i,j,b]==marg[i,j,b,o] for i,j,b in root)
    n=matched=pairs=0
    for k in range(10,end+1):
        trace,passed=C.logs(f'spot{k}')
        assert passed==['PASS','exact','branch','enclosures',str(k)]
        m=[int(u) for u in trace[3:trace.index('branches')]]
        assert trace[:3]==['domain',str(k),'moments'] and len(m)==len(driver.required(k)) and min(m)>0
        branches=positive=0;records={}
        for j,b,pins in blocks():
            c,=[v for v in pins if norm(v)==2]
            a,=[v for v in pins if norm(v)==1]
            for v in ball:
                if norm(v)!=1 or v==a or C.kind(C.index(a),C.index(v),C.index(c))!=k:continue
                for x in (0,1):
                    for r in range(3):
                        values={}
                        for i in fields:
                            y=marg[i,j,b,v] if x else tot[i,j,b]-marg[i,j,b,v]
                            z=rem[i,j,b,v] if x else root[i,j,b]-rem[i,j,b,v]
                            assert 0<=z<=y
                            values[i]=Q((y-z,z,y)[r],L.Z[i])
                        ok=not x or (r!=1 and all(L.distance(t,v)!=1 for t,s in pins.items() if s))
                        assert all(bool(a)==ok for a in values.values())
                        branches+=1;positive+=ok
                        if ok:records[j,b,v,x,r]=L.dot(L.d,values)/L.dot(L.w,values)
        scores=[a-records[j,1,v,x,r] for (j,b,v,x,r),a in records.items() if not b and (j,1,v,x,r) in records]
        assert min(scores)>=0 and max(scores)<1
        assert trace[-9:]==['branches',str(branches),'positive',str(positive),'pairs',str(len(scores)),'sample_max',*L.bounds(max(scores),24)]
        n+=branches;matched+=positive;pairs+=len(scores)
    if end==21:assert n==720
    print('verified sample records',n,'positive',matched,'comparisons',pairs)
def full(end=21):
    assert hashlib.sha256(Path('candidate/weights.txt').read_bytes()).hexdigest()=='ad903329aa2b856363143dd9353a4fa86f7bc8a11b03dc4fac23be6203431562'
    assert Path('candidate/weights.txt').read_bytes()==Path('../pkg10/ten/candidate/weights.txt').read_bytes()
    run('budget',budget.check);run('global',global_bound.check);run('controls',controls.verify)
    run('census',C.main)
    run('reconcile'+str(end),R.review,end)
    for k in range(10,end+1):
        run('peaks'+str(k),P.verify,k)
        if k in (20,):
            original=C.logs('original'+str(k))
            assert original[-2]==['best_lower',float(.96).hex()]
            assert C.nums(original[-1][4:])['peaks']==0 and not any(x[0]=='retain' for x in original)
            def signature(rows):
                for line in rows:
                    if line[0] in ('best_lower','retain'):continue
                    t=line[:]
                    if 'peaks' in t:t[t.index('peaks')+1]='*'
                    yield t
            assert list(signature(original))==list(signature(C.logs('sweep'+str(k))))
            assert max(h for l,h in P.stream(k).values())<.96
            print('matched original and lower screen block diagnostics',k)
        run('threshold'+str(k),H.verify,k)
    if end==21:
        run('joint',joint.report,end)
        run('aggregate',H.collect,end)
        sample(end)
        import rule,sharp,elite,necessity,confirm
        run("confirm",confirm.check)
        run("elite",elite.verify)
        run("necessity",necessity.check)
        run('sharp',sharp.sharp,end)
        run("rule",rule.audit,end)
    print('PASS arithmetic, screening records and threshold decisions',end)
if __name__=='__main__':full(*map(int,sys.argv[1:]))
