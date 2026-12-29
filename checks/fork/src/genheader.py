"""Retain the archived graph algorithms intact. Replace the domain iterators."""
from pathlib import Path
for src,limit in [('mixed','int type(M m)'),('disconnect','void inspect(int x,int kind)')]:
    t=Path('../a11geo/'+src+'.cpp').read_text()
    Path('work/'+src+'.hpp').write_text(t[t.index('#include "geometry.hpp"'):t.index(limit)])
