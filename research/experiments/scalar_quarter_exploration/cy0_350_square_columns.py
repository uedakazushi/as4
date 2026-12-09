import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
for name in ['C_sb_100','C_sb_110','C_sb_001','C_sb_010','C_sb_000','C_sd_110']:
 j=json.loads(Path('work/350_'+name+'_full.json').read_text());Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in j['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(j['C'])).applyfunc(s.expand);print(name,flush=True)
 for col in [1,5,8,9]:print(col,[(k,s.factor(v))for k,v in enumerate(F[:,col])if v],flush=True)
