import sys,json,itertools
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_quarter_three_commutators_complete import pbw
from verify_x_full22 import exact_hilbert_from_coefficients
r=next(r for r in json.load(open('certificates/scalar_quarter_line_one_projection_reduction_certificate.json'))['all32_normalized_support_kernels']if r['case']=='product_align'and r['support']==[0,0,0]);B=s.Matrix(r['B']);tt=s.symbols('t:7');Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K)
points=[('both_h1',[0,0,-1,0,1,1,-1]),('both_plus',[0,1,-1,1,1,0,0]),('both_minus',[0,1,-1,-1,1,0,0]),('one_h1',[0,0,-1,0,0,1,-1])]+[(name,[t,0,0,0,0,e,1-e])for name,t in [('exceptional',1),('quantum_boundary',0)]for e in [1+s.I,1-s.I]];out=[]
for name,p in points:
 BB=B.subs(dict(zip(tt,p)));F=(Z*BB*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());R=R.T.rref()[0].T.applyfunc(s.factor);print(name,p,'ranks',R.cols,BB[:4,:].rank(),flush=True);rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k]))for i,j in itertools.product(range(4),repeat=2)if R[4*i+j,k]]for k in range(R.cols)];dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,4);print('Hilbert',dims,flush=True);found=[]
 if dims==[1,4,10,20,35]and BB[:4,:].rank()==4:
  for perm in itertools.permutations(range(4)):
   try:ck=pbw(R[[4*i+j for i in perm for j in perm],:]);found.append([perm,ck]);break
   except (AssertionError,s.matrices.exceptions.NonInvertibleMatrixError):pass
  print('PBW',found,flush=True);print('relations',R.T,flush=True)
 out.append({'case':name,'parameters':list(map(str,p)),'symmetric_rank':BB[:4,:].rank(),'hilbert':dims,'PBW':found,'R':[[str(t)for t in row]for row in R.tolist()]})
open('work/273_pair_reps.json','w').write(json.dumps(out,indent=2)+'\n')
