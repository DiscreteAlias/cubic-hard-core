"""Replay one or several placement sweeps using temporary moment tables."""
from generate import *
import time
assert __debug__
def required(k):
    assert 10<=k<=21
    return [0,1,2 if k in (11,14,16,19) else 3,4 if 14<=k<=18 else 5]+[
        [],[8],[8],[9],[6],[7],[7,16],[7,17],[6,7,18],[9,19],[8,20],[8,9,21]][k-10]
def execute(k,fd,mode):
    env=dict(os.environ,**{'TABLE'+str(t):str(x) for t,x in fd.items()})
    def run(title,args):
        with open('proof/'+title+str(k)+'.log','w') as out,open('work/'+title+str(k)+'.err','w') as err:
            sp.run(args,stdout=out,stderr=err,env=env,pass_fds=tuple(fd.values()),check=True)
        print(Path('proof/'+title+str(k)+'.log').read_text().splitlines()[-1],flush=True)
    if mode!='spot':
        if k in (20,):
            run('original',['work/paired',str(k)])
            assert not Path(f'proof/near{k}.txt').stat().st_size
            run('sweep',['work/low',str(k)])
        elif k==21:run('sweep',['work/last',str(k)])
        else:run('sweep',['work/paired',str(k)])
    if mode!='sweep':
        run('spot',[sys.executable,'-B','src/spot.py',str(k)])
def task(ks,mode):
    cache={}
    for j,k in enumerate(ks):
        print(time.ctime(),'geometry',k,mode,flush=True)
        fd={}
        for t in required(k):
            p=Path(f'work/g{t}.zst')
            if p.is_file() or t in cache:continue
            print(time.ctime(),'build',t,flush=True)
            f=generate(t)
            verify(t,f)
            if any(t in required(v) for v in ks[j+1:]):
                dest=fresh()
                compress(f,dest)
                cache[t]=dest
            fd[t]=f
        for t in required(k):
            if t in fd:continue
            if t in cache:
                z=cache[t];os.lseek(z,0,0);fd[t]=unpack(z)
                if all(t not in required(v) for v in ks[j+1:]):
                    os.close(cache.pop(t))
            else:
                with open(f'work/g{t}.zst','rb') as v:fd[t]=unpack(v)
            verify(t,fd[t])
        execute(k,fd,mode)
        for v in fd.values():os.close(v)
        print(time.ctime(),'checked',k,flush=True)
    assert not cache
if __name__=='__main__':
    assert sys.argv[1] in ('spot','sweep','both')
    task(list(map(int,sys.argv[2:])),sys.argv[1])
