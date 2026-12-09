import sys,json
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from itertools import combinations
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_quarter_three_commutators_projections import CASES
cert=json.loads(Path('certificates/scalar_quarter_three_commutators_projections_certificate.json').read_text())
report=[]
for rec in cert['full_cyclic_kernels']:
 name=rec['case'];N=s.Matrix.hstack(*[s.Matrix([s.sympify(x) for x in row]) for row in rec['kernel_coordinates']])
 # Rebase kernel so SS coordinates themselves are x,y,z; append homogeneous parameter if present.
 top=N[:3,:];piv=top.rref()[1];right=s.zeros(N.cols,3)
 for i,j in enumerate(piv):right[j,:]=top[:,piv].inv()[i,:]
 NB=N*right;hh=top.nullspace()
 if hh:NB=NB.row_join(N*hh[0])
 pars=s.symbols('x y z h')[:NB.cols];coord=(NB*s.Matrix(pars)).applyfunc(s.expand)
 B=s.zeros(9);pairs=list(combinations(range(3),2))+[(j,3+k) for j in range(3) for k in range(6)]+[(3+i,3+j) for i,j in combinations(range(6),2)]
 for t,(i,j) in zip(coord,pairs):B[i,j]=t;B[j,i]=-t
 print(name,'rank',B.rank(), 'B=',B.tolist(),flush=True)
 # Pfaffian recursively; rank<=6 exactly all principal 8-Pfaffians vanish.
 def pf(M):
  n=M.rows
  if n==0:return s.S.One
  return s.expand(sum((-1)**j*M[0,j]*pf(M.extract([k for k in range(1,n) if k!=j],[k for k in range(1,n) if k!=j])) for j in range(1,n)))
 pp=[s.factor(pf(B.extract(I,I))) for I in combinations(range(9),8)]
 print('pf8',pp,flush=True)
 G=s.groebner([x for x in pp if x],*pars,extension=s.I) if any(pp) else None
 print('ideal',G,flush=True)
 report.append({'case':name,'parameters':list(map(str,pars)),'kernel_normalized':list(map(str,coord)),'matrix':[[str(x) for x in row] for row in B.tolist()],'pf8':list(map(str,pp)),'generic_rank':B.rank(),'pf8_groebner':str(G)})
Path('work/258_quarter_ranks.json').write_text(json.dumps(report,indent=2)+'\n')
