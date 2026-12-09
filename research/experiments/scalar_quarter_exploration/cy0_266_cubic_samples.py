import sys,json,sympy as s
from pathlib import Path
from itertools import product
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_x_full22 import exact_hilbert_from_coefficients
src=json.loads(Path('certificates/scalar_quarter_line_transverse_projections_certificate.json').read_text())['all_six_projection_kernels'];out=[]
points=[(1,1,-1,2,1),(1,2,3,4,-6),(1,0,0,0,0),(0,1,0,2,3),(0,0,1,2,3),(0,0,0,1,1),(0,0,0,1,0),(0,0,0,0,1)]
for rec in src:
 if not rec['case'].startswith('cubic'):continue
 B=s.Matrix([[s.sympify(v) for v in row] for row in rec['coefficient_matrix']]);ts=s.symbols('t:5');Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,rec['quadrics'])),*K)
 for p in points:
  C=B.subs(dict(zip(ts,p)));rr=C.rank();ru=C[:4,:].rank();print(rec['case'],p,'rank',rr,'U',ru,flush=True)
  if rr!=6 or ru!=4:continue
  F=(Z*C*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k])) for i,j in product(range(4),repeat=2) if R[4*i+j,k]] for k in range(6)];dims,_=exact_hilbert_from_coefficients(rel,s.QQ_I,4);print('dims',dims,flush=True);out.append({'case':rec['case'],'point':p,'hilbert':dims})
Path('work/266_cubic_samples.json').write_text(json.dumps(out,indent=2)+'\n')
