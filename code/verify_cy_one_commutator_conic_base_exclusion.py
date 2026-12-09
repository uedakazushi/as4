"""Exclude the smooth-conic-base five-dimensional symmetric projection.
This does not claim that all rank-five SS projections are of this type.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import json
import sympy as s
from verify_scalar_large_commutators import K,product_basis,cyclic,certificate
from verify_cy_three_commutators_reduction import Y,tensor_quad


def main():
 root=Path(__file__).resolve().parents[1]
 a,b,c,d=Y;qs=[a*a+b*b+c*c,a*d,b*d,c*d,d*d]
 U=s.Matrix.hstack(*map(tensor_quad,qs));Km=s.Matrix.hstack(*K)
 A=s.zeros(5);A[0,4]=A[4,0]=s.Rational(1,2)
 for i in range(1,4):A[i,i]=-1
 mons=[s.prod(Y[i] for i in ww) for ww in combinations_with_replacement(range(4),4)]
 products=[s.Poly(qs[i]*qs[j],*Y) for i,j in combinations_with_replacement(range(5),2)]
 mult=s.Matrix([[p.coeff_monomial(m) for p in products] for m in mons]);assert mult.rank()==14 and A.rank()==5
 Cb=product_basis();Cm=s.Matrix.hstack(*[cyclic(Cb[:,j],1) for j in range(21)])
 SS=U*A*U.T;sol,free=Cm.gauss_jordan_solve(-cyclic(s.Matrix(list(SS)),1));sol=sol.subs({v:0 for v in free});C=s.zeros(6)
 for vv,(i,j) in zip(sol,combinations_with_replacement(range(6),2)):C[i,j]=C[j,i]=vv
 J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1
 C-=C[0,5]*J;assert C==s.diag(0,0,s.Rational(1,4),0,s.Rational(1,4),s.Rational(1,4))
 mix=s.Matrix.hstack(*[s.kronecker_product(U[:,i],kk)+s.kronecker_product(kk,U[:,i]) for i in range(5) for kk in K])
 lin=s.Matrix.hstack(*[cyclic(mix[:,j],1) for j in range(30)]);ker=s.Matrix.hstack(*lin.nullspace());assert ker.cols==15
 x=s.symbols('x:15');g=s.Symbol('g');B=s.Matrix(5,6,list(ker*s.Matrix(x)))
 assert lin*ker==s.zeros(256,15)
 D=(C+g*J-B.T*A.inv()*B).applyfunc(s.expand)
 abc=[0,1,3];v=s.Matrix([x[2],x[6],-x[4]]);norm=(v.T*v)[0]
 assert D[abc,abc]==norm*s.eye(3)-v*v.T
 # Norm nonzero gives rank two; norm zero leaves zero or one isotropic orbit.
 assert ((norm*s.eye(3)-v*v.T)*v).applyfunc(s.expand)==s.zeros(3,1)
 assert s.expand(s.trace(D[abc,abc])-2*norm)==0
 # The zero vector gives an actual d^2 in the relation graph, with no correction.
 graph=U+Km*B.T*A.inv()
 assert graph[:,4].subs({x[2]:0,x[4]:0,x[6]:0})==s.eye(16)[:,15]
 # Normalize the unique nonzero isotropic orbit via SO3 on a,b,c.
 sub={x[2]:0,x[4]:1,x[6]:s.I};Dn=D.subs(sub);ids=[0,2,3,4,5]
 assert Dn[1,1]==1
 S=(Dn[ids,ids]-Dn[ids,1:2]*Dn[1:2,ids]).applyfunc(s.expand)
 linear={x[1]:x[9]+s.I*x[0],x[3]:-x[0],x[12]:g+s.I*x[10],x[7]:g+s.I*x[5]}
 S2=S.subs(linear).applyfunc(s.expand)
 solved11=s.solve(S2[1,1],x[11])[0]
 solved13=s.solve(S2[1,3].subs(x[11],solved11),x[13])[0]
 solved14=s.solve(S2[1,4],x[14])[0]
 residual=S2.subs({x[11]:solved11,x[13]:solved13,x[14]:solved14}).applyfunc(s.expand)
 expected=s.zeros(5);expected[3,3]=g*g;expected[3,4]=expected[4,3]=g*(x[8]+s.I*x[9]);expected[4,4]=g*g+4*s.I*g*x[10]-2*s.I*g*x[5]+s.Rational(1,4)
 assert (residual-expected).applyfunc(s.expand)==s.zeros(5)
 assert expected.subs(g,0)[4,4]==s.Rational(1,4)
 report={'status':'PASS','scope':'Only U=dV + k(a^2+b^2+c^2), equivalently the smooth-conic-base projection; no claim of rank-five coverage.',
  'projection_quadrics':list(map(str,qs)),'multiplication_rank':14,'SS_rank':5,
  'mixed_kernel_dimension':15,'linear_certificate':certificate(lin),
  'mixed_kernel_columns':[[str(v) for v in ker[:,j]] for j in range(15)],
  'B':[[str(v) for v in row] for row in B.tolist()],
  'fixed_KK':[[str(v) for v in row] for row in C.tolist()],
  'Schur_rank_requirement':1,'leading_Gram':'norm(v) I3-v v^T',
  'zero_vector_obstruction':'actual d^2 relation',
  'isotropic_linear_substitution':{str(a):str(b) for a,b in linear.items()},
  'isotropic_elimination':{str(x[11]):str(solved11),str(x[13]):str(solved13),str(x[14]):str(solved14)},
  'final_contradiction':['gamma^2=0','gamma^2+4i gamma x10-2i gamma x5+1/4=0'],
  'limitations':['Other five-dimensional symmetric projections, including other possible rank-five quadratic-relation systems, remain unclassified.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_conic_base_exclusion_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: smooth-conic-base one-commutator projection excluded; full cyclic kernel, all norm branches and exact 1/4 contradiction')
if __name__=='__main__':main()
