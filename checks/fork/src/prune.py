"""Check old list integrity and keep every row whose interval could reach 97/100."""
from hashlib import sha256
from pathlib import Path
import census as C
from fractions import Fraction as Q
def build():
    for family in ('pair','second'):
        assert Path(f'../{family}/candidate/weights.txt').read_bytes()==Path('candidate/weights.txt').read_bytes()
        folder=Path('..',family,'proof')
        for k in (range(2,8) if family=='pair' else range(4,13)):
            cut=.97 if family=='pair' else {9:.93,10:.93,11:.94}.get(k,.96)
            assert Q(cut)<Q(97,100)
            log=folder/f'sweep{k}.log'
            rows=log.read_text().splitlines();end=rows[-1].split()
            assert end[:3]==['completed',str(k),'0']
            trace=C.nums(end[4:])
            assert not any(trace[x] for x in ('pending','low','high','fail'))
            seen=set();held={r[7:] for r in rows if r.startswith('retain ')}
            path=folder/f'near{k}.txt'
            used=0
            out=Path('work')/f'{family}{k}.txt'
            with out.open('w') as f:
                for s in path.open():
                    s=s.strip();held.discard(s)
                    m,r,q,w,x,y=s.split()
                    seen.add(int(m))
                    a,b=map(float.fromhex,(x,y))
                    assert 0<a<=b<1 and b>=cut
                    if b>=.97:
                        print(s,file=f);used+=1
            assert not held and len(seen)==trace['peaks']
            print(family,k,sha256(path.read_bytes()).hexdigest(),len(seen),used,sha256(out.read_bytes()).hexdigest())
            sub=Path('proof')/out.name
            content=out.read_bytes()
            if sub.exists():assert sub.read_bytes()==content
            else:sub.write_bytes(content)
if __name__=='__main__':build()

