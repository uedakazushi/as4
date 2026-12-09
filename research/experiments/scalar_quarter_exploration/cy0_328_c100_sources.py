import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
rec=json.loads(Path('work/327_N3_c_100_pf.json').read_text());xx=s.symbols('xi:10');C=s.Matrix(rec['Cr']);Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in rec['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*C).applyfunc(s.expand)
for name,sub in [('component3',{xx[j]:0 for j in range(4,10)}),('component8',{xx[j]:0 for j in [2,3,4,5,6,8]}),('component5',dict({xx[j]:0 for j in [1,4,6,9]},**{})),('component1',{xx[j]:0 for j in [2,6,9]})]:
 FF=F.subs(sub).applyfunc(s.expand);print(name)
 for j in range(11):print(j,[(i,str(s.factor(v)))for i,v in enumerate(FF[:,j])if v!=0])
Path('work/328_c100_F.json').write_text(json.dumps([[str(v)for v in row]for row in F.tolist()],indent=2)+'\n')
