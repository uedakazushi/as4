import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
for name in ['BC_G','BC_H','BC_J','BC_K','BC_L0','BC_L1']:
 r=json.loads(Path('work/352_'+name+'_full.json').read_text());Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in r['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(r['C'])).applyfunc(s.expand);out=[name,'H '+str([s.factor(s.sympify(h))for h in r['H']])]
 for j in range(11):out.append('COL '+str(j)+' '+str([(k,s.factor(e))for k,e in enumerate(F[:,j])if e]))
 Path('work/352_'+name+'_columns.txt').write_text('\n'.join(out)+'\n')
