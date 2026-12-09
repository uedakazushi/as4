import sys,json,itertools
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_x_full22 import exact_hilbert_from_coefficients
rs={r['case']:r for r in json.load(open('work/268_tangent_kernels.json'))};out=[]
for name,params in [('rank2_scalar',[1,2,3,0,0,1,0]),('rank2_scalar',[s.I,1,0,0,1,0,1]),('rank2_scalar',[0,1,0,0,0,0,1]),('rank1_cross0',[-6*s.I,0,6*s.I,2,3,4,1]),('rank1_cross0',[0,0,0,1,0,1,1]),('rank1_cross0',[0,0,0,0,0,0,1])]:
 r=rs[name];B=s.Matrix(r['B']).subs(dict(zip(s.symbols('t:7'),params)));Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);F=Z*B*Z.T;R=s.Matrix.hstack(*F.columnspace());print(name,params,'ranks',R.cols,B[:4,:].rank(),flush=True)
 if R.cols==6:
  rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k]))for i,j in itertools.product(range(4),repeat=2)if R[4*i+j,k]]for k in range(6)];dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,4);print(dims,flush=True)
  out.append({'case':name,'parameters':list(map(str,params)),'symmetric_rank':B[:4,:].rank(),'Hilbert':dims})
open('work/268_remaining_samples.json','w').write(json.dumps(out,indent=2)+'\n')
