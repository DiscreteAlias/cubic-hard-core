"""Check the archived output without rebuilding the large moment arrays."""
import sys,contextlib,io,hashlib
from pathlib import Path
from fractions import Fraction as Q
import budget,controls,global_bound,peaks as P,joint,census as C,reconcile as R,spot,rays,jump,exchange,floor,stuck,both,pairs,corner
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
    for k in range(4,end+1):
        trace,passed=C.logs(f'spot{k}')
        assert passed==['PASS','exact','branch','enclosures',str(k)]
        m=[int(u) for u in trace[3:trace.index('branches')]]
        assert trace[:3]==['domain',str(k),'moments'] and len(m)==len({0,k,*map(C.shape,C.anchors(k))}) and min(m)>0
        branches=positive=0;records={}
        for j,b,pins in blocks():
            c,=[v for v in pins if norm(v)==2]
            for v in ball:
                if norm(v)!=2 or v==c or C.kind(C.index(v),C.index(c))!=k:continue
                for x in (0,1):
                    for r in range(3):
                        values={}
                        for i in fields:
                            y=marg[i,j,b,v] if x else tot[i,j,b]-marg[i,j,b,v]
                            z=rem[i,j,b,v] if x else root[i,j,b]-rem[i,j,b,v]
                            assert 0<=z<=y
                            values[i]=Q((y-z,z,y)[r],L.Z[i])
                        ok=not x or all(L.distance(t,v)!=1 for t,s in pins.items() if s)
                        assert all(bool(a)==ok for a in values.values())
                        branches+=1;positive+=ok
                        if ok:records[j,b,v,x,r]=L.dot(L.d,values)/L.dot(L.w,values)
        scores=[a-records[j,1,v,x,r] for (j,b,v,x,r),a in records.items() if not b and (j,1,v,x,r) in records]
        assert min(scores)>=0 and max(scores)<1
        assert trace[-9:]==['branches',str(branches),'positive',str(positive),'pairs',str(len(scores)),'sample_max',*L.bounds(max(scores),24)]
        n+=branches;matched+=positive;pairs+=len(scores)
    if end==12:assert n==816
    print('verified sample records',n,'positive',matched,'comparisons',pairs)
def cross():
    A=C.logs('sweep4');B=C.logs('cross4')
    assert B[:6]==A[:6]
    p,=[z for z in B if z[0]=='progress']
    assert p==next(z for z in A if z[0]=='progress') and B[-1]==['completed',*p[1:]]
    assert p[3]=='262144'
    n=C.nums(p[4:])['peaks']
    old=Path('proof/near4.txt').read_text().splitlines()
    new=Path('proof/cross4.txt').read_text().splitlines()
    assert len(new)==841 and len({line.split()[0] for line in new})==n
    assert sorted(new)==sorted(old[:len(new)])
    assert float.fromhex(B[-2][1])==max(float.fromhex(line.split()[4]) for line in new)
    print('PASS ordinary and compressed scans agree on first block',n,'supports with',len(new),'records')
def diagonal_check():
    def stripped(name):
        v=C.logs(name)
        assert v[-1][:3]==['completed','9','0']
        if name=='original9':
            assert v[-2][0]=='best_lower' and float.fromhex(v[-2][1])==.96
            assert C.nums(v[-1][4:])['peaks']==0
        else:assert float.fromhex(v[-2][1])>.93
        return [u[:u.index('peaks')+1]+u[u.index('peaks')+2:] if 'peaks' in u else u
                for u in v if u[0] not in ('best_lower','retain')]
    assert stripped('original9')==stripped('sweep9')
    print('PASS diagonal count and zeros in both screens')
def raycheck(end):
    rays.report(end);rays.certify(end)
def main(end):
    data=Path('candidate/weights.txt').read_bytes()
    assert hashlib.sha256(data).hexdigest()=='ad903329aa2b856363143dd9353a4fa86f7bc8a11b03dc4fac23be6203431562'
    for p in ['../pkg10/ten','../two','../pair']:
        assert Path(p,'candidate/weights.txt').read_bytes()==data
    run('controls',controls.verify)
    run('global',global_bound.check)
    run('budget',budget.check)
    if end==12:
        run('axial',R.review,5)
        run('axial-diagonal',R.review,8)
        run('reconcile',R.review,end)
    sample(end);cross()
    for k in range(4,end+1):run('peaks'+str(k),P.verify,k)
    if end==12:
        diagonal_check()
        run("joint",joint.report,end)
        run("rays",raycheck,end)
        run("jump",jump.verify,end)
        run("exchange",exchange.verify)
        run("stuck",stuck.verify)
        run("simultaneous",both.verify)
        run("floor",floor.verify,end)
        with contextlib.redirect_stdout(io.StringIO()) as fp:pairs.sources()
        assert fp.getvalue()==Path("proof/failures.txt").read_text()
        run("vacancies",pairs.check)
        run("corner",corner.verify)
    print('PASS recorded outputs and exact arithmetic')
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 12)
