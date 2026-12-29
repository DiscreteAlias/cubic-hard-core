"""Combine unmodified word construction with the policy and checkers."""
from pathlib import Path
import hashlib,sys
s=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(s).hexdigest()=='f13e142ce1549aac71ca6f1bacd6c956e4d360b2ab2d6ecea87a4945cc7779fc'
z=s.decode().split('Row key(')[0]+'\n#include <fstream>\n#include "fast.inc"\n#include "shrink.inc"\n'
def read(q):return (Path(__file__).resolve().parent/q).read_text()
c=read('coord.inc').replace('#include "frame.hpp"','')
e=read('eval.inc').replace('#include "coord.inc"',c)
a=read('adversary.cpp').replace('#include "eval.inc"',e).replace('#include "group.inc"\n#include "shrink.inc"','')

kind=sys.argv[2]
if kind=='finite':
    a=a.replace('#include "verify3.inc"','#include "retain.inc"')
    a=a.replace('#include "gap.inc"\n#include "both.inc"', '#include "finite_gap.inc"')
    a=a.replace('shrink_graph(x.G);x.solve();','ends_test.compress(x);gap(x.G,.030);')
elif kind=='strong':
    a=a.replace('#include "both.inc"','#include "strong.inc"')
else:
    assert kind=='adaptive'
Path(kind+'.cpp').write_text(z+a+'\n'+read('driver.inc'))
