"""Optional smoke test of interruption recovery with the first geometry."""
import sys,os,time,subprocess as sp
from pathlib import Path
from run import required
from generate import unpack,digest
def checkpoint():
    k=10;home=Path.cwd()
    out=Path('work/restart')
    out.mkdir()
    (out/'proof').mkdir();(out/'work').mkdir()
    ref=(home/'proof/sweep10.log').read_text().splitlines()
    refprogress=[r for r in ref if r.startswith('progress ')]
    high=(home/'proof/near10.txt').read_text().splitlines()
    fds={}
    for t in required(k):
        with open(f'work/g{t}.zst','rb') as f:fd=unpack(f)
        assert digest(fd)==Path(f'proof/grid{t}.log').read_text().split()[-1]
        fds['TABLE'+str(t)]=str(fd)
    for stage,n in enumerate([1,3]):
        log=out/f'sweep{stage}.log'
        err=out/f'err{stage}.log'
        with log.open('w') as stdout,err.open('w') as stderr:
            p=sp.Popen([home/'work/paired','10'],env=dict(os.environ,**fds),pass_fds=tuple(map(int,fds.values())),cwd=out,stdout=stdout,stderr=stderr)
            try:
                while p.poll() is None and log.read_text().count('progress ')<n:time.sleep(.04)
                assert p.poll() is None
                assert (out/'work/progress10.dat').is_file()
                if stage:assert 'restored blocks 1 through 262144' in err.read_text()
            finally:
                if p.poll() is None:p.terminate()
                p.wait()
        progress=[r for r in log.read_text().splitlines() if r.startswith('progress ')]
        assert len(progress)==n and progress==refprogress[:n]
        keys=progress[-1].split()
        count=int(keys[keys.index('peaks')+1])
        def first(lines):
            hits=set();data=[]
            for line in lines:
                s=line.split()[0];hits.add(s)
                if len(hits)>count:break
                data.append(line)
            return sorted(data)
        expected=first(high);assert expected==first((out/'proof/near10.txt').read_text().splitlines())
        print('stage',stage,'blocks',n,'high supports',count,'intervals',len(expected))
    print('PASS partial interruption and restoration')
if __name__=='__main__':checkpoint()
