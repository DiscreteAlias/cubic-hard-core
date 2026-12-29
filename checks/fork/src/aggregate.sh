#!/usr/bin/env bash
set -euo pipefail
source src/env.sh
for last in "$@";do
    python3 -B src/reconcile.py "$last" >"proof/reconcile$last.log"
    python3 -B src/threshold.py collect "$last" >"proof/levels$last.log"
    python3 -B src/overall.py "$last" >"proof/overall$last.log"
    python3 -B src/joint.py "$last" >"proof/joint$last.log"
    python3 -B src/rule.py "$last" >"proof/rule$last.log"
    tail -1 "proof/reconcile$last.log"
    grep 'maximum' "proof/joint$last.log"
    grep -E '^all (97|blocked97|clean98) ' "proof/levels$last.log"
done
