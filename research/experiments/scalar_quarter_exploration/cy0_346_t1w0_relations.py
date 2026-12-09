import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K
a,b,c,d=Y
j=json.loads(Path('work/345_fat_sc_t1w0_pf.json').read_text());z=s.symbols('xi:7');Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in j['U']],*K);C=s.Matrix(j['Cr']);F=(Z*s.diag(*([1]*5+[s.I]*6))*C).subs(z[3],0).applyfunc(s.expand)
for k in range(11):
 entries=[(m,v)for m,v in enumerate(F[:,k])if v];print(k,entries)
