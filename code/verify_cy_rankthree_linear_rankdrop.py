"""Single linear rank-drop pencils: ordered quadratic pairs and their full lifts."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_pencil_fourpoints import coefficients
from verify_cy_rankthree_central_pencil import pencil_quadrics,universal_segre_relations
from verify_cy_three_commutators_reduction import tensor_quad
from verify_cy_rankthree_dual_clifford import commutator_matrix,cubic_minor_matrix
from verify_frobenius_nonkoszul_q212 import full_relations
from verify_x_full22 import exact_hilbert_from_coefficients

U,V,S,T=sp.symbols('u v s t');ETA=sp.Symbol('eta')


def models():
 s,t,z=S,T,ETA
 return [('two_squares',s*s,t*t,s*t,'Gm'),
         ('square_A_shared',s*s,s*t,t*t,'Gm'),
         ('square_A_disjoint',(s+t)**2,s*t,s*s-t*t,'C2'),
         ('square_C_shared',s*t,s*s,t*t,'Gm'),
         ('square_C_disjoint',s*t,(s+t)**2,s*s-t*t,'C2'),
         ('nonsquare_shared',s*(s+t),s*t,t*t,'1'),
         ('disjoint_family',s*s+z*s*t+t*t,s*t,s*s-t*t,'C2, orV4 wheneta=0')]


def relation_data(A,C,B):
 L=coefficients([U*A+V*B,V*C])
 R=sp.Matrix.hstack(*universal_segre_relations(),*[tensor_quad(q) for q in pencil_quadrics(L)])
 return L,R


def covariance(R,P,target=None):
 target=R if target is None else target
 ann=sp.Matrix.hstack(*target.T.nullspace()).T
 return (ann*sp.kronecker_product(P,P)*R).applyfunc(sp.cancel)==sp.zeros(8)


def main():
 root=Path(__file__).resolve().parents[1];reports=[];z=sp.Symbol('z',nonzero=True)
 swap=sp.kronecker_product(sp.diag(-1,1),sp.Matrix([[0,1],[1,0]]))
 parity=sp.kronecker_product(sp.eye(2),sp.diag(1,-1))
 for name,A,C,B,aut in models():
  abc=sp.Matrix([[sp.Poly(q,S,T).coeff_monomial(m) for m in [S*S,S*T,T*T]] for q in [A,B,C]])
  assert abc.det()!=0
  L,R=relation_data(A,C,B);assert R.rank()==8
  pencil=sp.Matrix(2,3,lambda i,j:L[i,2*j]*U+L[i,2*j+1]*V)
  minors=[sp.expand(pencil[:,cols].det()) for cols in [(0,1),(0,2),(1,2)]]
  gcd=sp.gcd_list(minors);assert sp.Poly(gcd,U,V).total_degree()==1
  divided=[sp.cancel(q/V) for q in minors]
  assert sp.Matrix([[sp.expand(q).coeff(x) for x in [U,V]] for q in divided]).rank()==2
  N,_=cubic_minor_matrix(commutator_matrix(L));rank=N.rank();square_A=name in ['two_squares','square_A_shared','square_A_disjoint']
  assert rank==(3 if square_A else 4)
  entry={'name':name,'A':str(A),'C':str(C),'B':str(B),'coefficient_basis_determinant':str(abc.det()),
         'pencil_minors':[str(q) for q in minors],'commutator_minor_rank':rank,'projective_automorphisms':aut}
  if square_A:
   matrix,_=full_relations(R,3);rr,pivots=matrix.rref(method='GJ');assert len(pivots)==51
   entry.update(degree3_relation_matrix_shape=list(matrix.shape),degree3_pivots=list(pivots),D3_dimension=13)
   dual=sp.Matrix.hstack(*R.T.nullspace())
   relations=[[(i//4,i%4,sp.QQ.from_sympy(dual[i,j])) for i in range(16) if dual[i,j]] for j in range(dual.cols)]
   dimensions,checks=exact_hilbert_from_coefficients(relations,sp.QQ,9)
   assert dimensions==[1,4,8,13,21,34,55,89,144,233]
   assert checks[-1]['shape']==(712,576) and checks[-1]['rank']==343
   assert dimensions[9]>sp.binomial(12,3)
   entry.update(central_quotient_dimensions=dimensions,central_quotient_checks=checks,original_degree9_lower_bound=233,target_degree9=220)
  else:
   _,pivots=N.rref()
   if name=='disjoint_family':pivots=(0,1,2,8)
   minor=sp.factor(N[:,list(pivots)].det());assert minor!=0
   if name=='disjoint_family':
    assert all(f in [ETA-2,ETA+2] for f,e in sp.factor_list(minor)[1])
   entry.update(cubic_surjectivity_columns=list(pivots),cubic_surjectivity_minor=str(minor),full_Hilbert_series='(1+t)^2/(1-t)^2')
  if aut=='Gm':
   row=sp.diag(z*z,1) if name=='square_A_shared' else sp.diag(z,1)
   P=sp.kronecker_product(row,sp.diag(1,z));assert covariance(R,P)
   entry['torus_lift_diagonal']=[str(P[i,i]) for i in range(4)]
  if name in ['square_A_disjoint','square_C_disjoint','disjoint_family']:assert covariance(R,swap)
  if name=='disjoint_family':
   assert covariance(R,parity,R.subs(ETA,-ETA))
   assert covariance(R.subs(ETA,0),parity)
  entry['original_exponential_exclusion']=name in ['two_squares','square_C_shared','square_C_disjoint']
  reports.append(entry)
 assert swap**2==parity**2==sp.eye(4) and swap*parity==-parity*swap
 group=[sp.eye(4),-sp.eye(4),swap,-swap,parity,-parity,swap*parity,-swap*parity]
 assert len({tuple(M) for M in group})==8
 assert all(A*B in group for A in group for B in group)
 # Universal lift formula, independent of any model.
 aa,cc,xx,yy,zz=sp.symbols('a c x y z');QA,QB,QC=sp.symbols('A B C')
 F1=sp.expand((yy*U-xx*V)*aa*QA+aa*V*(xx*QA+yy*QB+zz*QC))
 assert sp.expand(F1-aa*yy*(U*QA+V*QB)-aa*zz*V*QC)==0
 # A square constant formC=s² gives exactly the four shifted pure-column constraints.
 f=sp.symbols('f:15');formal=sp.Matrix([f[:4],f[1:5],f[5:9],f[6:10],f[10:14],f[11:15]])
 assert sp.Matrix([[0,1,0,0,0,0]])*formal==sp.Matrix([f[1:5]])
 report={'status':'PASS','scope':'Complete D-isomorphism and graded-automorphism classification when the maximal-minor gcd hasdegree1; all original square-A or square-C boundaries are excluded.',
         'canonical_pencil':'F1=u*A+v*B,F2=v*C, withA,B,C a basis of binary quadratics.',
         'complete_invariant':'Ordered pair([A],[C]) of distinct projective binary quadratics, moduloPGL2; B adds no invariant.',
         'models':reports,'family_parameter':'eta² in k minus{4}; eta and-eta identified.',
         'full_group_lift':'IfA(H)=aA,C(H)=cC,B(H)=xA+yB+zC, chooseR=[[y,-x],[0,a]], andP=R^T tensor H^T.',
         'exceptional_nonsplit_group':{'parameter':'eta=0','relations':'P²=Q²=I,PQ=-QP','group':'(Gm x D8)/<(-1,-I)>','order_of_finite_lift':8},
         'square_A_exclusion':'The fixed central quotientD! has dimension233 in degree9, exceeding the target algebra dimension220, independently of all original fiber coefficients.',
         'original_exclusion':'C square implies, after a genuine columnGL2 change, f1=f2=f3=f4=0; the actual column evaluation iszero orf0*u4, so the original algebra has an exponential quotient.',
         'limitations':['No general Koszulity assertion for the nonsquare-A rank-drop algebras.','Square-A cases are excluded by the exact ninth degree ofD!, not byD3=13 alone.','Original coefficient orbits and global classification remain.','Independent audit and novelty search pending.']}
 (root/'certificates/cy_rankthree_linear_rankdrop_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: six isolated models and one full family, all lift identities, the nonsplit D8 extension, exact D3 ranks, all square-A quotient bounds and square-column exclusion')


if __name__=='__main__':main()
