"""Finite checks for geometric reduction of zero-commutator CY projections.

The rank-one reconstruction, generic-section argument, factoriality and Bezout
coverage are proved in the manuscript; the finite checks do not replace them.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import json
import sympy as s

def main():
 root=Path(__file__).resolve().parents[1];a,b,c,d,t,lam,mu=s.symbols('a b c d t lam mu');W=[a,b,c];Y=[a,b,c,d]
 qs=[a*a,b*b,c*c,a*b,a*c,b*c];mons=[s.prod(W[i] for i in inds) for inds in combinations_with_replacement(range(3),4)]
 products=s.Matrix([[s.Poly(qs[i]*qs[j],*W).coeff_monomial(m) for i,j in combinations_with_replacement(range(6),2)] for m in mons]);assert products.rank()==15
 Z=s.Matrix([[qs[0],qs[3],qs[4]],[qs[3],qs[1],qs[5]],[qs[4],qs[5],qs[2]]]);assert Z.adjugate()==s.zeros(3)
 # A primitive polynomial vector reconstructs a rank-one matrix without
 # a common factor. This identity is checked universally, not sampled.
 cc=s.symbols('c0:12');linear=s.Matrix(3,4,cc)*s.Matrix(Y);rankone=linear*linear.T;assert rankone.adjugate()==s.zeros(3)
 # Every quadric relation in a six-space extending a rank5 conic system
 # belongs to the displayed singular pencil; the manuscript proves exhaustivity
 # by grouping terms by d-degree and using gcd(q,qprime)=1.
 q=a*a+b*b+c*c;m=s.symbols('m0:6');M=s.Matrix([[m[0],m[3],m[4]],[m[3],m[1],m[5]],[m[4],m[5],m[2]]]);bv=s.Matrix(W);qp=(bv.T*M*bv)[0]
 six=s.Matrix([d*d,a*d,b*d,c*d,q,qp]);A=s.zeros(6);A[0,4]=A[4,0]=lam/2;A[0,5]=A[5,0]=mu/2;A[1:4,1:4]=-lam*s.eye(3)-mu*M
 assert s.expand((six.T*A*six)[0])==0
 null=s.Matrix([0,0,0,0,mu,-lam]);assert A*null==s.zeros(6,1) and A.det()==0
 # The same prime-coordinate localization as217 works for the rank6 cone.
 z=s.symbols('z0:6');Q=z[0]*z[5]-sum(z[i]**2 for i in range(1,5));assert s.hessian(Q,z).rank()==6
 assert s.hessian(sum(z[i]**2 for i in range(1,5)),z[1:5]).rank()==4
 assert s.cancel(Q.subs(z[5],sum(z[i]**2 for i in range(1,5))/z[0]))==0
 cases=[]
 for e in [2,3,4]:
  HS=(1-t*t)*(1-t**e)/(1-t)**6;degree=s.limit((1-t)**4*HS,t,1);assert degree==2*e
  series=s.series(HS,t,0,4).removeO().expand();quadrics=21-series.coeff(t,2);assert quadrics==(2 if e==2 else 1)
  map_degrees=[n for n in range(1,5) if n*degree<=8];assert map_degrees==([1,2] if e==2 else [1])
  cases.append({'complete_intersection':[2,e],'degree':int(degree),'quadratic_relation_dimension':int(quadrics),'possible_generic_map_degrees':map_degrees,'Hilbert_series':str(HS)})
 report={'status':'PASS','scope':'Every zero-commutator CY target has a generically finite quadratic map onto an integral threefold CI(2,e) in P5, e=2,3,4. The e2 pencil has no rank5 member.',
  'geometric_proof':'CY_ZERO_COMMUTATORS_IMAGE_REDUCTION.tex: lower-dimensional images, primitive rank-one UFD reconstruction, factorial cone, isolated Bezout intersections and exhaustive d-degree comparison.',
  'Veronese_product_rank':15,'universal_rankone_minors':'all zero','rank5_extension_pencil':str(A),'pencil_null_vector':str(null),
  'remaining_image_cases':cases,'rank5_members':'Impossible in any six-quadric space admitting a rank6 relation, by the full rank5 classification and the two-dimensional singular pencil.',
  'limitations':['This is a complete necessary geometric reduction, not classification or regularity of the remaining CI charts.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_zero_commutators_image_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: Veronese reconstruction identities, no-rank5 extension pencil and all CI degree/Hilbert possibilities; coverage proved in manuscript',flush=True)
if __name__=='__main__':main()
