"""Rerun and compare the first fifteen blocks of geometry 21 and a later restart boundary without recovery."""
from pathlib import Path
import hashlib,os,subprocess,sys
from run import required
rows=15*262144
def repeat(binary='work/last'):
    one(binary,0,rows,'retest21')
    one(binary,145*262144,152*262144,'join21')
def one(binary,lo,hi,name):
    # A completed local replay survives retries of the other range.
    if Path(f'proof/{name}.txt').exists():
        assert Path(f'proof/{name}.log').read_text().splitlines()[-1].startswith(f'completed 21 {lo} {hi} ')
        return
    fds=tuple(int(os.environ['TABLE'+str(i)]) for i in required(21))
    out=Path('work/retest')
    (out/'proof').mkdir(parents=True,exist_ok=True)
    with Path(f'proof/{name}.log').open('w') as log, (out/'stderr').open('w') as err:
        subprocess.run([str(Path(binary).resolve()),'21',str(lo),str(hi)],env=dict(os.environ,SAVE_BLOCK='1'),cwd=out,pass_fds=fds,stdout=log,stderr=err,check=True)
    (out/'proof/near21.txt').replace(f'proof/{name}.txt')
def check():
    ref=Path('proof/sweep21.log').read_text().splitlines()
    trial=Path('proof/retest21.log').read_text().splitlines()
    def clean(lines):return [s for s in lines if not s.startswith('retain ')]
    a=clean(trial)
    assert a[-3].startswith('progress 21 0 '+str(rows)+' ')
    assert a[-2].startswith('best_lower ')
    assert a[-1].split()==['completed']+a[-3].split()[1:]
    assert a[:-2]==clean(ref)[:len(a)-2]
    assert sum(t.startswith('progress ') for t in a)==15
    names=a[-3].split()
    n=int(names[names.index('peaks')+1])
    high=Path('proof/retest21.txt').read_bytes().splitlines()
    assert len({r.split()[0] for r in high})==n
    kept={s[7:].encode() for s in trial if s.startswith('retain ')}
    assert kept<=set(high)
    assert float.fromhex(a[-2].split()[1])==max(float.fromhex(x.split()[4].decode()) for x in high)
    from itertools import islice
    with Path('proof/near21.txt').open('rb') as f:
        got=[s.strip() for s in islice(f,len(high))]
    assert sorted(got)==sorted(high)
    print('PASS repeated blocks 15 supports',rows,'retained supports',n,'intervals',len(high),'sorted sha256',hashlib.sha256(b'\n'.join(sorted(high))+b'\n').hexdigest())
    prev=clean(Path('proof/before21.log').read_text().splitlines())
    assert prev==clean(ref)[:len(prev)]
    assert prev[-1].startswith('progress 21 0 38273024 ')
    with Path('proof/near21.txt').open('rb') as f:
        before=f.read(3890354)
    assert hashlib.sha256(before).hexdigest()==Path('proof/before21.sha256').read_text().strip()
    assert len(before.splitlines())==47278
    print('PASS matching earlier trace through 146 blocks and all 47278 retained intervals')
    more=clean(Path('proof/join21.log').read_text().splitlines())
    lo=145*262144
    assert more[-1].split()==['completed']+more[-3].split()[1:]
    blocks=[v.split() for v in ref if v.startswith('progress ')]
    diff=[v.split() for v in more if v.startswith('progress ')]
    def cells(v):return {k:int(y) for k,y in zip(v[4::2],v[5::2],strict=True)}
    base=cells(blocks[144])
    assert len(diff)==7
    for j,v in enumerate(diff,146):
        assert v[:4]==['progress','21',str(lo),str(j*262144)]
        assert cells(v)=={k:x-base[k] for k,x in cells(blocks[j-1]).items()}
    sub=Path('proof/join21.txt').read_bytes().splitlines()
    masksets={t.split()[0] for t in sub}
    assert len(masksets)==cells(diff[-1])['peaks']
    lines=Path('proof/near21.txt').read_bytes().splitlines()
    assert sorted(sub)==sorted(r for r in lines if r.split()[0] in masksets)
    print('PASS boundary replay of blocks 146 through 152, retained intervals',len(sub))
if __name__=='__main__':
    if len(sys.argv)>1:repeat(sys.argv[1])
    check()
