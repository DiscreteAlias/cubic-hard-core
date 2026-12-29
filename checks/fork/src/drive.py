from runtables import *
def run(k,binary='work/paired',cut=.952,test=0):
    inputs=need(k)
    assert all(load(t) for t in inputs)
    for j in range(8):
        fds={t:os.open(file(t),os.O_RDONLY) for t in inputs}
        args=[binary,str(k)]
        if test:args+=['0',str(test)]
        status('start',args,'tables',inputs)
        log=Path(f'work/test{k}.log' if test else f'proof/sweep{k}.log')
        if not test:Path(f'proof/cut{k}.txt').write_text(cut.hex()+'\n')
        try:
            with log.open('w') as out,open(f'work/sweep{k}.err','w') as err:
                ret=sp.run(args,env=dict(os.environ,**{'TABLE'+str(t):str(f) for t,f in fds.items()}),pass_fds=tuple(fds.values()),stdout=out,stderr=err)
        finally:
            for f in fds.values():os.close(f)
        if not ret.returncode:
            line=log.read_text().splitlines()[-1]
            status(line)
            assert line.startswith(f'completed {k} 0 ')
            return
        status('interrupted',ret.returncode)
        if ret.returncode!=-9:ret.check_returncode()
        time.sleep(12);wait(2500)
    raise RuntimeError(k)
def done(k):
    p=Path(f'proof/sweep{k}.log')
    return p.is_file() and len(p.read_text().splitlines()) and p.read_text().splitlines()[-1].startswith(f'completed {k} 0 ')
if __name__=='__main__':
    if len(sys.argv)>1:pending=list(map(int,sys.argv[1:]))
    else:pending=[22,20,21]+list(range(23,52))
    for last in [22,35,51]:
        queue=[k for k in pending if k<=last and not done(k)]
        req={k:need(k) for k in queue}
        while queue:
            ready=[k for k in queue if all(Path(f'proof/grid{t}.log').is_file() and file(t).is_file() for t in req[k])]
            if not ready:
                time.sleep(5);continue
            k=ready[0]
            wait(int(os.environ.get("SWEEPFREE","1600")))
            if k==22:run(k,test=320)
            run(k)
            queue.remove(k)
    status('finished')

