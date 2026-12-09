"""Seven symmetric-projection candidates at two CY commutators.
This is a structural reduction, NOT AS existence or orbit classification of
all seven candidate families. One known quantum family supplies a witness.
"""
from pathlib import Path
from itertools import combinations, combinations_with_replacement, permutations, product
import json
import sympy as sp
from verify_scalar_large_commutators import K,product_basis,volume,cyclic,certificate,WORDS,INDEX,PAIRS
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quantum import parameters,relations

a,b,c,d=Y
CASES={
 'V_rank2':[a*a,a*b,b*b,c*d],
 'V_rank1_zero':[a*a,a*b,b*b,c*c],
 'V_rank1_nonzero':[a*a,a*b,b*b,c*c+a*d],
 'V_rank0_rank1':[a*a,a*b,b*b,a*c],
 'V_rank0_rank2':[a*a,a*b,b*b,a*c+b*d],
 'Segre_shared':[a*a,a*b,a*c,b*c],
 'Segre_disjoint':[a*c,a*d,b*c,b*d]}


def symmetric_matrix_from_coefficients(v,n):
 C=sp.zeros(n)
 for value,(i,j) in zip(v,combinations_with_replacement(range(n),2)):
  C[i,j]=C[j,i]=value
 return C


def main():
 root=Path(__file__).resolve().parents[1]
 J6=sp.zeros(6);J6[0,5]=J6[5,0]=1;J6[1,4]=J6[4,1]=-1;J6[2,3]=J6[3,2]=1
 assert J6*J6==sp.eye(6)
 # Universal zero-SS Schur congruence; rank and isotropic dimension follow in the proof.
 g=sp.Symbol('gamma',nonzero=True);bb=sp.symbols('b:60');B=sp.Matrix(10,6,bb)
 F=sp.zeros(10).row_join(B).col_join(B.T.row_join(g*J6))
 P=sp.eye(16);P[10:,:10]=-J6*B.T/g
 target=sp.diag(-B*J6*B.T/g,g*J6)
 assert (P.T*F*P-target).applyfunc(sp.expand)==sp.zeros(16)
 # The parabolic action that reduces the rank-three relation branch to five types.
 xx=sp.Matrix([a,b]);yy=sp.Matrix([c,d]);Z=sp.Matrix(2,2,sp.symbols('z:4'));AA=sp.Matrix(2,2,sp.symbols('l:4'));MM=sp.Matrix(2,2,sp.symbols('m:4'));BB=sp.Matrix(2,2,sp.symbols('b:4'));cc=sp.symbols('c:3');CC=sp.Matrix([[cc[0],cc[1]],[cc[1],cc[2]]])
 poly=(2*xx.T*BB*yy+yy.T*CC*yy)[0]
 tr=sp.expand(poly.subs({**dict(zip(xx,AA*xx)),**dict(zip(yy,Z*xx+MM*yy))},simultaneous=True))
 Bp=AA.T*BB*MM+Z.T*CC*MM;Cp=MM.T*CC*MM
 assert sp.expand(tr-tr.subs({c:0,d:0})-(2*xx.T*Bp*yy+yy.T*Cp*yy)[0])==0
 Cbasis=product_basis();Cmap=sp.Matrix.hstack(*[cyclic(Cbasis[:,j],1) for j in range(21)])
 mon4=[sp.prod(Y[i] for i in word) for word in combinations_with_replacement(range(4),4)]
 reports=[];expected_dims=[12,14,12,14,12,13,9]
 for (name,qs),expected_dim in zip(CASES.items(),expected_dims):
  products=[sp.Poly(qs[i]*qs[j],*Y) for i,j in combinations_with_replacement(range(4),2)]
  mult=sp.Matrix([[p.coeff_monomial(mon) for p in products] for mon in mon4]);assert mult.rank()==9
  A=sp.zeros(4)
  if name.startswith('V'):
   A[0,2]=A[2,0]=sp.Rational(1,2);A[1,1]=-1;expected_rank=3
  else:
   A[0,3]=A[3,0]=sp.Rational(1,2);A[1,2]=A[2,1]=-sp.Rational(1,2);expected_rank=4
  assert A.rank()==expected_rank and sp.expand((sp.Matrix(qs).T*A*sp.Matrix(qs))[0])==0
  U=sp.Matrix.hstack(*map(tensor_quad,qs));SS=U*A*U.T;ssvec=sp.Matrix(list(SS))
  particular,free=Cmap.gauss_jordan_solve(-cyclic(ssvec,1));particular=particular.subs({v:0 for v in free})
  C0=symmetric_matrix_from_coefficients(particular,6);C0-=C0[0,5]*J6
  Kmat=sp.Matrix.hstack(*K);constant=SS+Kmat*C0*Kmat.T
  assert cyclic(sp.Matrix(list(constant)),1)==sp.zeros(256,1)
  mixed=sp.Matrix.hstack(*[sp.kronecker_product(U[:,i],k)+sp.kronecker_product(k,U[:,i]) for i in range(4) for k in K])
  linear=sp.Matrix.hstack(*[cyclic(mixed[:,j],1) for j in range(24)])
  kernel=sp.Matrix.hstack(*linear.nullspace());assert kernel.cols==expected_dim
  fullmap=linear.row_join(Cmap);assert len(fullmap.nullspace())==expected_dim+1
  assert linear*kernel==sp.zeros(256,expected_dim)
  reports.append({'name':name,'quadrics':list(map(str,qs)),'multiplication_rank':9,
                  'SS_matrix':[[str(v) for v in row] for row in A.tolist()],
                  'SS_rank':expected_rank,'fixed_KK_matrix':[[str(v) for v in row] for row in C0.tolist()],
                  'mixed_kernel_dimension':expected_dim,'affine_cyclic_dimension':expected_dim+1,
                  'mixed_kernel_columns':[[str(v) for v in kernel[:,j]] for j in range(kernel.cols)],
                  'linear_certificate':certificate(linear),'symmetric_projection_test':'rank[A B]=4',
                  'full_flattening_test':'rank[[A,B],[B^T,C0+gammaJ]]=6; necessary, not asserted sufficient'})
 # Known quantum CY witness in the disjoint Segre projection, all t!=0,1.
 tt=sp.Symbol('t',nonzero=True);qq=parameters(1,tt,1/tt,1);w=sp.zeros(256,1)
 for sigma in permutations(range(4)):
  inv=[(sigma[j],sigma[i]) for i in range(4) for j in range(i+1,4) if sigma[i]>sigma[j]]
  w[INDEX[sigma]]=sp.prod(-qq[i,j] for i,j in inv)
 assert cyclic(w,1).applyfunc(sp.cancel)==sp.zeros(256,1)
 F=sp.Matrix(16,16,list(w));RR=relations(qq);piv=[4*i+j for i,j in PAIRS]
 assert (F-RR*F[piv,:]).applyfunc(sp.cancel)==sp.zeros(16)
 flat_minor=sp.factor(F[piv,piv].det());assert flat_minor!=0
 flip=sp.zeros(16)
 for i,j in product(range(4),repeat=2):flip[4*i+j,4*j+i]=1
 sym=(sp.eye(16)+flip)/2;FF=(sym*F*sym).applyfunc(sp.cancel)
 ids=[2,3,6,7];ssminor=sp.factor(FF[ids,ids].det());assert ssminor!=0
 assert sp.factor(ssminor).subs(tt,1)==0
 UU=sp.Matrix.hstack(*[tensor_quad(q) for q in CASES['Segre_disjoint']])
 assert UU.row_join(sym*RR).rank()==4
 report={'status':'PASS','scope':'Structural reduction only: seven U types and all cyclic affine candidates, not seven AS families.',
         'zero_SS_universal_Schur_congruence':True,'rank3_parabolic_block_action':True,
         'seven_candidates':reports,'quantum_witness':{'parameters':'q01=q23=1,q02=q13=t,q03=q12=1/t,t!=0,1',
           'rank6_minor':str(flat_minor),'rank4_SS_minor':str(ssminor),'symmetric_projection_rank':4,'actual_commutator_dimension':2},
         'limitations':['Regularity, rank-six solution branches, full orbits and all automorphisms of the seven candidate systems remain to be solved.','Independent audit and global classification remain incomplete.']}
 (root/'certificates/cy_two_commutators_projection_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: seven two-commutator symmetric projections, full affine cyclic kernels, universal zero-SS reduction and quantum witness')
if __name__=='__main__':main()
