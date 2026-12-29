"""Re-evaluate recorded arithmetic and account for every support block.
Generating moment arrays, screening them and recounting integers are separate operations."""
import sys,contextlib,io,hashlib
from pathlib import Path
import controls,budget,global_bound,peaks as P,joint,census as C,reconcile as R,threshold as T
import next as X,cap,breaks,overall,rule
assert __debug__
def run(name,fn,*args):
    with contextlib.redirect_stdout(io.StringIO()) as fp:fn(*args)
    assert fp.getvalue()==Path(f'proof/{name}.log').read_text(),name
    print('checked',name,flush=True)
def fixed():
    raw=Path('candidate/weights.txt').read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='ad903329aa2b856363143dd9353a4fa86f7bc8a11b03dc4fac23be6203431562'
    assert raw==Path('../pkg10/ten/candidate/weights.txt').read_bytes()
    run('controls',controls.verify)
    run('budget',budget.check);run('global',global_bound.check)
    run('next7',X.verify,7);run('cap',cap.run);run('breaks',breaks.verify)
    run('census',C.main)
def review(end):
    fixed()
    run('reconcile'+str(end),R.review,end)
    n=nc=branches=0
    for k in range(20,end+1):
        assert P.cutoff(k)==.952
        run('peaks'+str(k),P.verify,k)
        run('threshold'+str(k),T.verify,k)
        data=P.classes(k)[0]
        n+=len(data);nc+=len(T.prepare(k)[0])
        s,=C.logs('spot'+str(k))
        if not data:assert s==['no','contenders',str(k)]
        else:
            b=sum(6 if key[1]==2 else 2 for key in data)
            assert s[:10]==['PASS','exact','branch','enclosures',str(k),'candidates',str(len(data)),'branches',str(b),'moments']
            assert len(s[10:])==len(C.D.need(k)) and sum(map(int,s[10:]))>0
            branches+=b
        overall.warm([k])
    print('peak cases',n,'spot branches',branches,'rounding cases',nc)
    run('levels'+str(end),T.collect,end)
    run('joint'+str(end),joint.report,end)
    run('rule'+str(end),rule.audit,end)
    run('overall'+str(end),overall.run,list(range(20,end+1)))
    if end==51:
        import pullback,escape,chains,finish,identity,lowpins,outer3,passage,vacancy,bridge,direction
        run('pullback',pullback.study,range(20,52))
        run('escape',escape.verify)
        run('chains',chains.check)
        run('finish',finish.verify3)
        run('outer3',outer3.verify)
        run('vacancy',vacancy.verify)
        run('passage',passage.verify,51)
        run('bridge',bridge.verify,51)
        run('direction',direction.verify)
        run('ident-geometry',identity.geom)
        run('lowpins',lowpins.verify)
        run('ident',identity.verify)
    print('PASS records, arithmetic and classifications through',end)
if __name__=='__main__':review(int(sys.argv[1]) if len(sys.argv)>1 else 51)
