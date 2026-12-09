import json,sys,sympy as s
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
u=s.symbols('u:12');r,v,g,f,j=s.symbols('r v g f j');C=s.Matrix(json.load(open('certificates/scalar_quarter_edge_matrix_component_complete_certificate.json'))['C']);D=s.diag(*([1]*5+[s.I]*6));a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,c*d]),*K)
for eps in [1,-1]:
 for name,vals,vars_ in [('B',[0,0,-2*eps*s.I*v,0,-2*eps*s.I*v,0,f,0,1,j,-v,v],[v,f,j]),('C',[0,0,2*eps*s.I*r,0,-2*eps*s.I*v,0,0,g,1,j,r,v],[r,v,g,j])]:
  B=(D*C.subs(dict(zip(u,vals)),simultaneous=True)*D).applyfunc(s.expand);dom=s.QQ_I.frac_field(*vars_);piv=list(DomainMatrix.from_Matrix(B).convert_to(dom).rref()[1]);R=Z*B[:,piv];T=s.kronecker_product(s.eye(4),R).row_join(s.kronecker_product(R,s.eye(4)));print('START',name,eps,flush=True);rank=len(DomainMatrix.from_Matrix(T.applyfunc(s.expand)).convert_to(dom).rref()[1]);print('RANK',name,eps,len(piv),rank,flush=True)
