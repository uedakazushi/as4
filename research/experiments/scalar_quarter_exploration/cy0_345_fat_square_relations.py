import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K
a,b,c,d=Y
for name in ['fat_sb_zero','fat_sb_triple','fat_sb_double','fat_sb_simple']:
 j=json.loads(Path('work/345_'+name+'_pf.json').read_text());Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in j['U']],*K);F=Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(j['Cr']);print(name,'Pf',j['pfaffians'],'H',j['H']);print('col1',list(F[:,1]))
