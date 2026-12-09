import sys,json,itertools
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_quarter_three_commutators_complete import pbw
from verify_x_full22 import exact_hilbert_from_coefficients
rs=json.load(open('certificates/scalar_quarter_line_one_projection_reduction_certificate.json'))['all32_normalized_support_kernels'];tt=s.symbols('t:5');out=[]
for name,key,points in [('P2',('product_align',[0,1,0]),[(0,0,1,0,0),(0,0,1,1,0)]),('P3',('product_other',[0,0]),[(1,-1,0,1,-1),(1,-1,1,1,-1)])]:
 r=next(r for r in rs if(r['case'],r['support'])==key);B=s.Matrix(r['B']);Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K)
 for p in points:
  BB=B.subs(dict(zip(tt,p)));F=(Z*BB*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());R=R.T.rref()[0].T.applyfunc(s.factor);rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k]))for i,j in itertools.product(range(4),repeat=2)if R[4*i+j,k]]for k in range(R.cols)];dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,4);print(name,p,'ranks',R.cols,BB[:4,:].rank(),'Hilbert',dims,flush=True);found=[]
  if dims==[1,4,10,20,35]:
   for perm in itertools.permutations(range(4)):
    try:ck=pbw(R[[4*i+j for i in perm for j in perm],:]);found.append([perm,ck]);break
    except (AssertionError,s.matrices.exceptions.NonInvertibleMatrixError):pass
   print('PBW',found,flush=True);print('relations',R.T,flush=True)
  out.append({'case':name,'parameters':p,'hilbert':dims,'PBW':found,'relations':[[str(t)for t in row]for row in R.tolist()]})
open('work/272_product_reps.json','w').write(json.dumps(out,indent=2)+'\n')
