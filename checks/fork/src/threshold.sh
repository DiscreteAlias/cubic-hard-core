#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
for k in "$@";do
  date -u
  python3 -B - "$k" <<'PY'
from contextlib import redirect_stdout
import sys
sys.path.insert(0,'src')
import threshold as t
k=int(sys.argv[1])
data=t.prepare(k)[0]
print('boundary cases',k,len(data),flush=True)
for file,cmd in [('breq',lambda:t.L.request(k,(None,None,data))),('both',lambda:t.S.emit(k,t.secondary))]:
    with open('work/'+file+str(k)+'.in','w') as f,redirect_stdout(f):
        if data:cmd()
PY
  if [[ -s work/breq$k.in ]];then
    time work/count <"work/breq$k.in" >"proof/boundcounts$k.txt" 2>"work/bcount$k.err"
    time work/second <"work/both$k.in" >"proof/boundsecond$k.txt" 2>"work/bsecond$k.err"
  fi
  python3 -B src/threshold.py verify "$k" > "proof/threshold$k.log"
  tail -1 "proof/threshold$k.log"
done
