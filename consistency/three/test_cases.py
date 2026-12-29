"""Exact replay of the region checks in one process, using a shared orbit dictionary."""
from pathlib import Path
import sys,runpy
base=Path(__file__).resolve().parent
def run(name,*files):
    sys.argv=[name,'local3.tsv','counts5.tsv',*files]
    runpy.run_path(str(base/name),run_name='__main__')
sys.argv=['certify.py','local3.tsv','counts5.tsv']
import certify
from fractions import Fraction
certify.check(0,Fraction(95,100),'weights0.tsv')
certify.check(150,Fraction(998,1000),'weights150.tsv')
a=('free-2000000.tsv','free2150000.tsv')
b=('robust-4.tsv','robust7.tsv')
d=('outer-1.tsv','outer2.tsv')
run('verify_free.py',*a)
run('all_masks.py',*b)
run('verify_outer.py',*d)
run('check_partial.py','partial20.tsv','weights0.tsv','weights150.tsv',*a)
run('min_partial.py','partial20.tsv',*a)
run('check_holes.py','holes8.tsv','1074272193','8',*b)
