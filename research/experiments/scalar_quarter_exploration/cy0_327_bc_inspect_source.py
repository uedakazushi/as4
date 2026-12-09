import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
for name in ['N3_bc_s0_00','N3_bc_s0_10','N3_d_110']:
 rec=json.loads(Path('work/327_'+name+'_pf.json').read_text());C=s.Matrix(rec['Cr']);Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in rec['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*C).applyfunc(s.expand);print(name);print('H',[s.factor(s.sympify(v))for v in rec['H']]);
 for j in range(11):
  terms=[(i,str(s.factor(v)))for i,v in enumerate(F[:,j])if v!=0];print(j,terms)
