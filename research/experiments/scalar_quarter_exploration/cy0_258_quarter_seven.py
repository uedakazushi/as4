import sys,json
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from itertools import product
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_quarter_three_commutators_projections import CASES
from verify_x_full22 import exact_hilbert_from_coefficients
x,y,z,h=s.symbols('x y z h');data=json.loads(Path('work/258_quarter_ranks.json').read_text())
points={'twisted_cubic':[(1,0,0),(0,1,0)],'conic_line':[(0,1,0),(1,0,0),(1,0,1)],'chain_lines':[(0,1,0)],'double_structure':[(0,0,1)]}
report=[]
for rec in data:
 name=rec['case']
 if name not in points:continue
 B=s.Matrix([[s.sympify(t) for t in row] for row in rec['matrix']]);Z=s.Matrix.hstack(*list(map(tensor_quad,CASES[name])),*K)
 for p in points[name]:
  F=(Z*B.subs(dict(zip((x,y,z),p)))*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());R=R.T.rref()[0].T
  print(name,p,'F13',s.Matrix(4,64,list(F)).rank(),'relations',R.T.tolist(),flush=True)
  rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k])) for i,j in product(range(4),repeat=2) if R[4*i+j,k]] for k in range(6)]
  dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,7);print('dims',dims,flush=True)
  report.append({'case':name,'point':p,'relations':[[str(t) for t in row] for row in R.T.tolist()],'hilbert':dims,'quotient_certificates':cert})
Path('work/258_quarter_seven.json').write_text(json.dumps(report,indent=2)+'\n')
