import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
for name in ['cd','bd','bc']:
 r=json.loads(Path('work/335_N3_sf_'+name+'_full.json').read_text());Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in r['U']],*K);C=s.Matrix(r['C']);F=(Z*s.diag(*([1]*5+[s.I]*6))*C).applyfunc(s.expand);print('MODEL',name,flush=True)
 for j in range(11):
  nz=[('abcd'[k//4]+'abcd'[k%4],str(s.factor(v)))for k,v in enumerate(F[:,j])if v!=0]
  if len(nz)<=3:print('COLUMN',j,nz,flush=True)
 print('H',list(map(s.factor,map(s.sympify,r['H']))),flush=True)
