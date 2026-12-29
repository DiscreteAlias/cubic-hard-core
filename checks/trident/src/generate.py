"""Build in anonymous memory, record the contents independently of segmentation."""
import os,sys,subprocess as sp,mmap,hashlib
from pathlib import Path
assert __debug__
def num(k):return int(Path(f'proof/masks{k}.log').read_text().splitlines()[0].split()[-1])
def length(k):return num(k)*(64 if k in (0,4,5) else 32)
def digest(fd):
    with mmap.mmap(fd,0,access=mmap.ACCESS_READ) as v:return hashlib.sha256(v).hexdigest()
def fresh():return os.memfd_create('moment')
def generate(k,first=None):
    fd=fresh()
    n=num(k);assert n
    def piece(a,b):
        log=Path(f'proof/part{k}-{a}-{b}.log')
        with log.open('w') as out,open(f'work/part{k}-{a}-{b}.err','w') as err:
            e=dict(os.environ,OUTPUT_FD=str(fd))
            cmd=['work/stream',str(k),str(a),str(b)]
            ret=sp.run(cmd,env=e,pass_fds=(fd,),stdout=out,stderr=err)
        if ret.returncode in (42,-9) and (b-a)>1200000:
            assert not log.with_suffix('.retry').exists()
            log.rename(log.with_suffix('.retry'))
            mid=(a+b)//2;piece(a,mid);piece(mid,b)
        else:
            ret.check_returncode()
            print(log.read_text().splitlines()[-1],flush=True)
    count=first or ((n+6199999)//6200000)
    for j in range(count):piece(n*j//count,n*(j+1)//count)
    assert os.fstat(fd).st_size==length(k)
    return fd
def verify(k,fd):
    assert os.fstat(fd).st_size==length(k)
    d=digest(fd)
    if k<4:
        ref=Path('../three/proof/grids.log').read_text().splitlines()[2*k+1]
        assert ref==f'{k} vals {num(k)} {length(k)} {d}'
    f=Path(f'proof/grid{k}.log')
    record=f'{k} vals {num(k)} {length(k)} {d}\n'
    if f.is_file():assert f.read_text()==record
    else:f.write_text(record)
    print(record.strip(),flush=True)
    return d
def compress(fd,dest):
    os.lseek(fd,0,0);sp.run(['zstd','-2','-T2','-qc'],stdin=fd,stdout=dest,check=True)
def unpack(src):
    fd=fresh()
    sp.run(['zstd','-qd','-c'],stdin=src,stdout=fd,check=True)
    return fd
if __name__=='__main__':
    for t in sys.argv[1:]:
        k=int(t)
        fd=generate(k)
        d=verify(k,fd)
        p=Path('work',f'g{k}.zst')
        with p.open('xb') as v:compress(fd,v)
        os.close(fd)
        with p.open('rb') as v:fd=unpack(v)
        assert digest(fd)==d;os.close(fd)
        print('checked compressed',k,p.stat().st_size,flush=True)
