"""Record all bytes used by the mixed moment families. A legacy file can have a tail."""
from pathlib import Path
import hashlib,sys
assert __debug__
for k in map(int,sys.argv[1:]):
    n=int(Path(f'proof/masks{k}.log').read_text().splitlines()[0].split()[-1])
    for ext,width in [('masks',8),('vals',64)]:
        path=Path(f'work/domain{k}.{ext}')
        h=hashlib.sha256()
        size=n*width
        assert path.stat().st_size==size or (ext=='vals' and k<2 and path.stat().st_size==width*(14644335,87734780)[k])
        with path.open('rb') as f:
            remaining=size
            while remaining:
                z=f.read(min(remaining,4<<20))
                assert z
                remaining-=len(z);h.update(z)
        print(k,ext,n,size,h.hexdigest(),flush=True)
