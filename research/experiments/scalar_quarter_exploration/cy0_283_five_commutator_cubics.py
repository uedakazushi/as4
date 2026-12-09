import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_quarter_three_commutators_complete import pf
j=json.load(open('work/283_five_polynomial_B.json'));B=s.Matrix(j['B']);x=s.Symbol('x');rr=s.Matrix([(-1)**i*pf(B.extract([j for j in range(5)if j!=i],[j for j in range(5)if j!=i]))for i in range(5)]);assert (B[:5,:5]*rr).applyfunc(s.expand)==s.zeros(5,1);hh=(rr.T*B[:5,5:]).applyfunc(s.factor)
for h in hh:print(h,flush=True)
Path('work/283_five_commutator_cubics.json').write_text(json.dumps({'SS_radical':list(map(str,rr)),'six_cubics':list(map(str,hh))},indent=2)+'\n')
