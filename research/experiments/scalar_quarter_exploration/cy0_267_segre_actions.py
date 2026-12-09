import sys,json
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r=json.load(open('certificates/scalar_quarter_line_transverse_projections_certificate.json'))['all_six_projection_kernels'][0];B=s.Matrix(r['coefficient_matrix']);Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);tt=s.symbols('t:7');A,C,D,E=s.symbols('A C D E');G=s.Matrix([[A,C],[D,E]]);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv()
HL=s.Matrix([[tt[1],(tt[3]-tt[4])/2],[(tt[3]-tt[4])/2,tt[6]]]);HM=s.Matrix([[tt[2],(tt[3]+tt[4])/2],[(tt[3]+tt[4])/2,tt[5]]])
for name,GG in [('L',s.diag(G,s.eye(2))),('M',s.diag(s.eye(2),G)),('swap',s.Matrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]]))]:
 P=s.kronecker_product(GG,GG)*Z;T=ZI*P[list(rows),:];assert (P-Z*T).applyfunc(s.expand)==s.zeros(16,10);Bnew=(T*B*T.T).applyfunc(s.expand);new=[Bnew[4,9],Bnew[0,1]/4,Bnew[0,2]/4,Bnew[0,3]/4,Bnew[1,2]/4,Bnew[1,3]/4,Bnew[2,3]/4];assert (Bnew-B.subs(dict(zip(tt,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(10)
 print(name,new,flush=True)
 if name!='swap':
  expL=G*HL*G.T if name=='L'else G.det()*HL;expM=G*HM*G.T if name=='M'else G.det()*HM
  assert (HL.subs(dict(zip(tt,new)),simultaneous=True)-expL).applyfunc(s.expand)==s.zeros(2)
  assert (HM.subs(dict(zip(tt,new)),simultaneous=True)-expM).applyfunc(s.expand)==s.zeros(2)
  assert s.expand(new[0]-G.det()*tt[0])==0
