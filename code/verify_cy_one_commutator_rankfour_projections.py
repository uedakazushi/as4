"""Sixteen (SS image, U) orbits for rank-four SS at one CY commutator.
This is a candidate reduction, not an existence or algebra-orbit classification.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import json
import sympy as s
from verify_scalar_large_commutators import K,product_basis,cyclic,certificate
from verify_cy_three_commutators_reduction import Y,tensor_quad

a,b,c,d=Y
CASES={
'S4_01':[a*c,a*d,b*c,b*d,a*a],
'S4_02':[a*c,a*d,b*c,b*d,a*b],
'S4_11':[a*c,a*d,b*c,b*d,a*a+c*c],
'S4_12':[a*c,a*d,b*c,b*d,a*a+c*d],
'S4_22':[a*c,a*d,b*c,b*d,a*b+c*d],
'S3_d2':[a*a,a*b,a*c,b*c,d*d],
'S3_d2_b2':[a*a,a*b,a*c,b*c,d*d+b*b],
'S3_d2_b2_c2':[a*a,a*b,a*c,b*c,d*d+b*b+c*c],
'S3_ad':[a*a,a*b,a*c,b*c,a*d],
'S3_ad_b2':[a*a,a*b,a*c,b*c,a*d+b*b],
'S3_ad_b2_c2':[a*a,a*b,a*c,b*c,a*d+b*b+c*c],
'S3_bd':[a*a,a*b,a*c,b*c,b*d],
'S3_bd_c2':[a*a,a*b,a*c,b*c,b*d+c*c],
'S3_bcd':[a*a,a*b,a*c,b*c,(b+c)*d],
'S3_b2':[a*a,a*b,a*c,b*c,b*b],
'S3_b2_c2':[a*a,a*b,a*c,b*c,b*b+c*c]}


def main():
 root=Path(__file__).resolve().parents[1]
 J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1
 Cb=product_basis();Cm=s.Matrix.hstack(*[cyclic(Cb[:,j],1) for j in range(21)])
 mons=[s.prod(Y[i] for i in w) for w in combinations_with_replacement(range(4),4)]
 reports=[]
 for name,qs in CASES.items():
  U=s.Matrix.hstack(*map(tensor_quad,qs));assert U.rank()==5
  A=s.zeros(5);A[0,3]=A[3,0]=s.Rational(1,2);A[1,2]=A[2,1]=-s.Rational(1,2)
  assert A.rank()==4 and s.expand((s.Matrix(qs).T*A*s.Matrix(qs))[0])==0
  ps=[s.Poly(qs[i]*qs[j],*Y) for i,j in combinations_with_replacement(range(5),2)]
  mult=s.Matrix([[p.coeff_monomial(m) for p in ps] for m in mons]);ks=mult.nullspace()
  expected=3 if name=='S3_b2' else 2 if name=='S3_b2_c2' else 1;assert len(ks)==expected
  xx=s.symbols('z:'+str(len(ks)));AA=s.zeros(5)
  for vv,(i,j) in zip(s.Matrix.hstack(*ks)*s.Matrix(xx),combinations_with_replacement(range(5),2)):
   AA[i,j]=AA[j,i]=vv if i==j else vv/2
  assert s.expand(AA.det())==0 and AA.rank()==4
  particular,free=Cm.gauss_jordan_solve(-cyclic(s.Matrix(list(U*A*U.T)),1));particular=particular.subs({v:0 for v in free})
  C=s.zeros(6)
  for vv,(i,j) in zip(particular,combinations_with_replacement(range(6),2)):C[i,j]=C[j,i]=vv
  C-=C[0,5]*J
  mix=s.Matrix.hstack(*[s.kronecker_product(U[:,i],kk)+s.kronecker_product(kk,U[:,i]) for i in range(5) for kk in K])
  lin=s.Matrix.hstack(*[cyclic(mix[:,j],1) for j in range(30)]);ker=s.Matrix.hstack(*lin.nullspace())
  expected_dim=15 if name.startswith('S4') else 19 if expected>1 else 16;assert ker.cols==expected_dim
  assert lin*ker==s.zeros(256,ker.cols)
  reports.append({'name':name,'quadrics':list(map(str,qs)),'multiplication_kernel_dimension':len(ks),
    'every_quadratic_relation_has_rank_at_most_four':True,'mixed_kernel_dimension':ker.cols,'affine_cyclic_dimension':ker.cols+1,
    'last_row_parameter_rank':ker[24:,:].rank(),'fixed_KK':[[str(v) for v in row] for row in C.tolist()],
    'mixed_kernel_columns':[[str(v) for v in ker[:,j]] for j in range(ker.cols)],'linear_certificate':certificate(lin),
    'full_multiplication_kernel':[[str(v) for v in vv] for vv in ks]})
 # Universal criterion after eliminating the rank-four SS block.
 bb=s.Matrix(1,6,s.symbols('b:6'));ll=s.Matrix(1,6,s.symbols('l:6'));DD=bb.T*ll+ll.T*bb
 T=s.zeros(6,5)
 for j in range(5):T[0,j]=-bb[j+1];T[j+1,j]=bb[0]
 assert bb*T==s.zeros(1,5) and (T.T*DD*T).applyfunc(s.expand)==s.zeros(5)
 report={'status':'PASS','scope':'Sixteen orbits of the pair (rank-four SS image, five-dimensional symmetric projection), not sixteen AS families.',
  'candidates':reports,'rank6_recognition':'b=last row of B must be nonzero, and D|ker(b)=0 for D=C0+gammaJ-B0^T A4^-1 B0.',
  'equivalent_rank_condition':'D=b^T*l+l^T*b for some row l.',
  'consequence':'If U contains any rank-four quadratic relation, every quadratic relation in U has rank at most four.',
  'already_classified_candidate':'S3_ad is the split-conic-base class from verifier150.',
  'limitations':['Rank-six equations, regularity and all coefficient orbits for the other fifteen candidates remain.','Rank-five SS systems are a separate remaining stratum.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: sixteen rank-four marked projections, every cyclic affine kernel and no rank-five relation in any of these U')
if __name__=='__main__':main()
