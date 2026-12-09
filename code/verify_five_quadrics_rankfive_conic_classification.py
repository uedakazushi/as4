"""Finite algebraic checks for the complete rank-five five-quadric theorem.

The dominance, degree and factoriality arguments are proved in the manuscript.
This checks the full quadratic syzygy space and all universal coordinate changes;
it is not a finite-sample substitute for that geometric proof.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import json
import sympy as s

def monomials(v,n):return [s.prod(v[i] for i in t) for t in combinations_with_replacement(range(len(v)),n)]
def coefficients(expr,mons,v):
 p=s.Poly(s.expand(expr),*v);return s.Matrix([p.coeff_monomial(m) for m in mons])
def main():
 root=Path(__file__).resolve().parents[1]
 a,b,c,d=s.symbols('a b c d');v=[b,c,d];bv=s.Matrix(v);B=(bv.T*bv)[0]
 quad=monomials(v,2);cub=monomials(v,3)
 dot=s.Matrix.hstack(*[coefficients(v[i]*m,cub,v) for i in range(3) for m in quad]);assert dot.shape==(10,18) and dot.rank()==10
 ms=s.symbols('m0:9');MM=s.Matrix(3,3,ms);f=bv.cross(MM*bv)
 cross=s.Matrix.hstack(*[s.Matrix.vstack(*[coefficients(s.diff(fi,m),quad,v) for fi in f]) for m in ms])
 assert cross.shape==(18,9) and cross.rank()==8 and dot*cross==s.zeros(10,9)
 assert cross.nullspace()==[s.Matrix([1,0,0,0,1,0,0,0,1])]
 assert s.expand((f.T*f)[0]-B*((MM*bv).T*MM*bv)[0]+((bv.T*MM*bv)[0])**2)==0
 # Divisibility by the irreducible rank-three form makes the symmetric
 # part of M scalar. All remaining skew matrices are retained.
 lam=s.symbols('lam');eq=coefficients((bv.T*MM*bv)[0]-lam*B,quad,v)
 sol=s.solve(list(eq),[ms[0],ms[4],ms[8],ms[3],ms[6],ms[7]],dict=True);assert len(sol)==1
 expected={ms[0]:lam,ms[4]:lam,ms[8]:lam,ms[3]:-ms[1],ms[6]:-ms[2],ms[7]:-ms[5]};assert sol[0]==expected
 w1,w2,w3=s.symbols('w1 w2 w3');w=s.Matrix([w1,w2,w3]);wb=(w.T*bv)[0];ww=(w.T*w)[0]
 skew=s.Matrix([[0,-w3,w2],[w3,0,-w1],[-w2,w1,0]])
 assert skew*bv==w.cross(bv)
 ff=bv.cross(skew*bv);assert (ff-(w*B-bv*wb)).applyfunc(s.expand)==s.zeros(3,1)
 h=ww*B-wb*wb;assert s.expand((ff.T*ff)[0]-h*B)==0
 qs=s.Matrix([a*a+h,*[a*v[i]+ff[i] for i in range(3)],B])
 assert s.expand(qs[0]*qs[4]-sum(qs[i]**2 for i in range(1,4)))==0
 AA=a-wb;target=s.Matrix([AA*AA,AA*b,AA*c,AA*d,B]);T=s.eye(5)
 for i in range(3):T[0,i+1]=-2*w[i];T[i+1,4]=-w[i]
 T[0,4]=ww;assert T.det()==1 and (T*qs-target).applyfunc(s.expand)==s.zeros(5,1)
 N=s.eye(4);N[0,1]=-w1;N[0,2]=-w2;N[0,3]=-w3;assert N.det()==1
 # The converse model has exactly one relation, and that relation has rank5.
 Y=[a,b,c,d];canonical=[a*a,a*b,a*c,a*d,b*b+c*c+d*d];quartic=monomials(Y,4)
 products=s.Matrix.hstack(*[coefficients(canonical[i]*canonical[j],quartic,Y) for i,j in combinations_with_replacement(range(5),2)])
 assert products.rank()==14 and len(products.nullspace())==1
 A=s.zeros(5);A[0,4]=A[4,0]=s.Rational(1,2)
 for i in range(1,4):A[i,i]=-1
 assert A.det()==s.Rational(1,4) and A.rank()==5
 assert s.expand((s.Matrix(canonical).T*A*s.Matrix(canonical))[0])==0
 # The quadric is smooth projectively and its chosen coordinate is prime:
 # the residual ternary form is irreducible over the algebraic closure
 # because a product of two linear forms has matrix rank at most2.
 assert s.hessian(B,v).det()==8
 z0,z1,z2,z3,z4=s.symbols('z0:5');Q=z0*z4-z1*z1-z2*z2-z3*z3
 assert s.hessian(Q,[z0,z1,z2,z3,z4]).det()==8
 assert s.expand(Q.subs(z4,(z1*z1+z2*z2+z3*z3)/z0))==0
 report={'status':'PASS','scope':'Every five-dimensional space of quadrics in four variables having a rank5 quadratic relation is GL4-equivalent to <a^2,ab,ac,ad,b^2+c^2+d^2>.',
  'geometric_proof':'FIVE_QUADRICS_RANKFIVE_CONIC_CLASSIFICATION.tex: unique quadratic relation, degree bounds for lower-dimensional images, factorial smooth-quadric cone, dominance and a full-rank differential point.',
  'quadratic_syzygy_map':{'shape':[10,18],'rank':10,'kernel_dimension':8,'cross_parameter_rank':8,'cross_kernel':'scalar matrices'},
  'universal_matrix_reduction':{str(k):str(v) for k,v in expected.items()},
  'universal_polynomials':list(map(str,qs)),'coordinate_change_on_quadrics':str(T),'coordinate_change_determinant':1,
  'source_linear_change':'a -> a-w1*b-w2*c-w3*d, determinant1; all wi allowed.',
  'canonical_projection':list(map(str,canonical)),'multiplication_rank':14,'relation_rank':5,'relation_determinant':'1/4',
  'CY_consequence':'The conic-base exclusion eliminates the entire one-commutator symmetric rank5 stratum. Combined with all sixteen rank4 projections, the whole one-commutator CY stratum is classified.',
  'limitations':['The geometric argument is a written proof, not formalized by these finite checks.','Independent audit, novelty search and the remaining global strata are incomplete.']}
 (root/'certificates/five_quadrics_rankfive_conic_classification_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all quadratic syzygies and universal rank5 conic normal-form identities; geometric coverage proved in manuscript',flush=True)
if __name__=='__main__':main()
