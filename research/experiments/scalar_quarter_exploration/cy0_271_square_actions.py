import sys,json,itertools
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pbw
from verify_x_full22 import exact_hilbert_from_coefficients
rs=json.load(open('certificates/scalar_quarter_line_one_projection_reduction_certificate.json'))['all32_normalized_support_kernels'];tt=s.symbols('t:5');A,B,C,D,u,v,g=s.symbols('A B C D u v g');out=[]
for name,key,G,points in [('S1',('square_align',[0,1,0]),s.Matrix([[A,v,0,u],[0,B,0,-2*B*v/A],[0,0,C,g],[0,0,0,B*B/A]]),[(0,1,0,0,1)]),('S2',('square_other',[0,0]),s.Matrix([[A,0,0,0],[0,B,0,0],[0,0,C,g],[0,0,0,D]]),[(s.I,1,0,1,1),(1,0,0,0,1),(1,0,1,0,1)])]:
 r=next(r for r in rs if (r['case'],r['support'])==key);BB=s.Matrix(r['B']);Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();coef=s.Matrix(list(BB)).jacobian(tt);ix=coef.T.rref()[1];BI=coef[list(ix),:].inv()
 P=s.kronecker_product(G,G)*Z;T=(ZI*P[list(rows),:]).applyfunc(s.cancel);assert (P-Z*T).applyfunc(s.cancel)==s.zeros(16,10);BN=(T*BB*T.T).applyfunc(s.cancel);new=(BI*s.Matrix(list(BN))[list(ix),:]).applyfunc(s.factor);assert (BN-BB.subs(dict(zip(tt,new)),simultaneous=True)).applyfunc(s.cancel)==s.zeros(10);print(name,'actions',new,flush=True)
 rr={'case':name,'action':list(map(str,new)),'points':[]}
 for p in points:
  F=(Z*BB.subs(dict(zip(tt,p)))*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());R=R.T.rref()[0].T.applyfunc(s.factor);rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k]))for i,j in itertools.product(range(4),repeat=2)if R[4*i+j,k]]for k in range(R.cols)];dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,4);print(p,'rank',R.cols,'Hilbert',dims,flush=True)
  found=[]
  if dims==[1,4,10,20,35]:
   for perm in itertools.permutations(range(4)):
    try:ck=pbw(R[[4*i+j for i in perm for j in perm],:]);found.append([perm,ck]);break
    except (AssertionError,s.matrices.exceptions.NonInvertibleMatrixError):pass
   print('PBW',found,flush=True);print('relations',R.T,flush=True)
  rr['points'].append({'parameters':list(map(str,p)),'hilbert':dims,'PBW':found,'R':[[str(t)for t in row]for row in R.tolist()]})
 out.append(rr)
open('work/271_square_actions.json','w').write(json.dumps(out,indent=2)+'\n')
