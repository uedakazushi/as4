import sys,json,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pbw
from verify_x_full22 import exact_hilbert_from_coefficients
r=json.load(open('certificates/scalar_quarter_line_transverse_projections_certificate.json'))['all_six_projection_kernels'][0];B=s.Matrix(r['coefficient_matrix']);Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);tt=s.symbols('t:7');v=s.symbols('v');out=[]
# rational parametrization h=2(1+v^2), x=(1+i)(1-v^2), y=2(1+i)v; h²=2(x²+y²)
for name,h,x,y,n in [('semisimple',2*(1+v*v),1+2*v-v*v,1-2*v-v*v,0),('nilpotent',s.sqrt(2),0,1,1)]:
 BB=B.subs(dict(zip(tt,[h,n,0,s.sympify(x+y)/2,s.sympify(y-x)/2,0,0])));F=(Z*BB*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());R=R.T.rref()[0].T.applyfunc(s.factor)
 print(name,'rank',R.cols,flush=True);print(R.T,flush=True)
 if name=='nilpotent':
  found=[]
  for perm in itertools.permutations(range(4)):
   try: ck=pbw(R[[4*i+j for i in perm for j in perm],:]);found.append((perm,ck));break
   except (AssertionError,s.matrices.exceptions.NonInvertibleMatrixError):pass
  print('PBW',found,flush=True)
  rel=[[(i,j,s.QQ.algebraic_field(s.I,s.sqrt(2)).from_sympy(R[4*i+j,k]))for i,j in itertools.product(range(4),repeat=2)if R[4*i+j,k]]for k in range(6)];dims,cert=exact_hilbert_from_coefficients(rel,s.QQ.algebraic_field(s.I,s.sqrt(2)),4);print('hilbert',dims,flush=True)
 else:found=[];dims=[]
 out.append({'name':name,'substitution':list(map(str,[h,n,0,s.sympify(x+y)/2,s.sympify(y-x)/2,0,0])),'R':[[str(z)for z in row]for row in R.tolist()],'pbw':found,'hilbert':dims})
Path('work/267_segre_relations.json').write_text(json.dumps(out,indent=2)+'\n')
