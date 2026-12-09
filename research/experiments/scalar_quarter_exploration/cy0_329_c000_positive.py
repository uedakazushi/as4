import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
xx=s.symbols('xi:10');rec=json.loads(Path('work/327_N3_c_000_pf.json').read_text());Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in rec['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(rec['Cr'])).applyfunc(s.expand);sub={xx[j]:0 for j in[2,4,5,8,9]}|{xx[6]:1};F=F.subs(sub);R=F.T.rref()[0][:6,:]
print('GENERIC_RELATIONS')
for j in range(6):print([(str('abcd'[k//4])+str('abcd'[k%4]),str(s.factor(v)))for k,v in enumerate(R[j,:])if v!=0])
Path('work/329_c000_positive.json').write_text(json.dumps({'F':[[str(v)for v in row]for row in F.tolist()],'R':[[str(v)for v in row]for row in R.T.tolist()]},indent=2)+'\n')
