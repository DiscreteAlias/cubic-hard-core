import os,sys,time,subprocess as sp,hashlib,shutil,math
from pathlib import Path
from domains import *
def memory():return int(Path('/proc/meminfo').read_text().split("MemAvailable:")[1].split()[0])//1024
def status(*a):print(time.ctime(),*a,'available',memory(),'disk',shutil.disk_usage('.').free//10**6,flush=True)
def wait(m=0):
    while memory()<m or Path('work/hold').exists():time.sleep(6)
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def file(k):return Path(f'work/g{k}.bin')
def load(k):
    p=Path(f'proof/grid{k}.log')
    if not p.exists():return False
    i,_,n,b,h=p.read_text().split()
    assert int(i)==k and int(b)==int(n)*width(k) and int(n)==num(k)
    if not file(k).exists():return False
    assert sha(file(k))==h
    return True
def num(k):return int(Path(f'proof/masks{k}.log').read_text().splitlines()[0].split()[-1])
def generate(k,limit=5500000,force=False):
    if load(k):return
    p=file(k)
    n=num(k);assert n
    def build(a,b):
        log=Path(f'proof/part{k}-{a}-{b}.log')
        if not force and log.is_file() and p.exists() and p.stat().st_size==width(k)*n:
            lines=log.read_text().splitlines()
            if lines and lines[-1].startswith(f'ready {k} {a} {b} '):return
        if Path(f'work/split{k}-{a}-{b}').exists():
            mid=(a+b)//2;build(a,mid);build(mid,b);return
        for j in range(8):
            if j:time.sleep(10)
            wait(int(os.environ.get('FREEMB','3072')))
            status('build',k,a,b,'try',j)
            with p.open('r+b' if p.exists() else 'w+b') as fd,log.open('w') as out,open(f'work/g{k}.err','w') as err:
                r=sp.run(['work/stream',str(k),str(a),str(b)],pass_fds=(fd.fileno(),),env=dict(os.environ,OUTPUT_FD=str(fd.fileno())),stdout=out,stderr=err)
            if not r.returncode:
                status(log.read_text().splitlines()[-1]);return
            status('interrupted',r.returncode)
            if r.returncode not in (-9,42):r.check_returncode()
            log.replace(Path('work',log.name+'.retry'))
            if b-a>850000 and (r.returncode==42 or j>=1):
                Path(f'work/split{k}-{a}-{b}').touch()
                mid=(a+b)//2;build(a,mid);build(mid,b);return
        raise RuntimeError(k)
    parts=math.ceil(n/limit)
    for t in range(parts):build(t*n//parts,(t+1)*n//parts)
    assert p.stat().st_size==n*width(k)
    txt=f'{k} vals {n} {p.stat().st_size} {sha(p)}\n'
    if k<10:assert txt==Path(f'../trident/proof/grid{k}.log').read_text()
    log=Path(f'proof/grid{k}.log')
    if log.exists():assert txt==log.read_text()
    else:log.write_text(txt)
    status('verified',txt.strip())
if __name__=='__main__':
    for t in sys.argv[1:]:generate(int(t))
