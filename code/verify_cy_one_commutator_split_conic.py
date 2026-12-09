"""Complete U=dV+k(ab): two regular classes and all automorphisms."""
from pathlib import Path
from itertools import combinations_with_replacement,product
import json
import sympy as s
from verify_scalar_large_commutators import K,cyclic,certificate
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_cy_two_commutators_disjoint_segre import PBW_check
from verify_cy_rankthree_binary_sextic import frobenius_report

x=s.symbols('x:16');g=s.Symbol('g');a,b,c,d=Y
qs=[d*d,d*a,d*b,a*b,d*c];U=s.Matrix.hstack(*map(tensor_quad,qs));Km=s.Matrix.hstack(*K);E=U.row_join(Km)
A=s.zeros(5);A[0,3]=A[3,0]=s.Rational(1,2);A[1,2]=A[2,1]=-s.Rational(1,2)
C=s.zeros(6);C[2,4]=C[4,2]=s.Rational(1,8)
J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1
B=s.Matrix([[(x[6]-x[4])/2,(x[13]-x[5])/2,x[0],(x[14]-x[8])/2,x[1],x[2]],
 [x[10],0,x[3],-x[12],x[4],x[5]],[-x[11],-x[12],x[6],0,x[7],x[8]],
 [x[9],0,x[10],0,x[11],x[12]],[0,0,x[13],0,x[14],x[15]]])
F=E*(A.row_join(B).col_join(B.T.row_join(C+g*J)))*E.T
D=(C+g*J-B[:4,:].T*A[:4,:4].inv()*B[:4,:]).applyfunc(s.expand)


def clean_relations(eps):
 def word(i,j):return s.eye(16)[:,4*i+j]
 def comm(i,j):return word(i,j)-word(j,i)
 return s.Matrix.hstack(comm(3,0),comm(1,0)-word(0,3),comm(1,3)+word(3,3),
  comm(2,0)-word(0,1),comm(2,3)+word(1,3),comm(2,1)+word(3,2)+eps*word(0,3))


def normal(eps):
 out={z:s.Integer(0) for z in x};out.update({x[3]:s.sympify(eps),x[11]:1,x[13]:1,x[5]:-1,g:-2});return out


def action(actual,eta=1):
 piv=list(E.T.rref()[1]);L=E[piv,:].inv();T=s.kronecker_product(actual,actual)
 return (L*(T*F*T.T)[piv,piv]*L.T/eta).applyfunc(s.cancel)


def main():
 root=Path(__file__).resolve().parents[1]
 assert cyclic(s.Matrix(list(F)),1)==s.zeros(256,1)
 mix=s.Matrix.hstack(*[s.kronecker_product(U[:,i],kk)+s.kronecker_product(kk,U[:,i]) for i in range(5) for kk in K])
 lin=s.Matrix.hstack(*[cyclic(mix[:,j],1) for j in range(30)]);assert len(lin.nullspace())==16
 mons=[s.prod(Y[i] for i in w) for w in combinations_with_replacement(range(4),4)]
 prods=[s.Poly(qs[i]*qs[j],*Y) for i,j in combinations_with_replacement(range(5),2)]
 assert s.Matrix([[p.coeff_monomial(m) for p in prods] for m in mons]).rank()==14
 reports=[]
 # Full rank6 is equivalent to D restricted to ker(last B row) being zero.
 for branch,sub in [('cd',{x[13]:0,x[14]:0,x[15]:1}),('ad_bd',{x[13]:1,x[14]:1,x[15]:0}),('ad',{x[13]:1,x[14]:0,x[15]:0})]:
  bb=B[4,:].subs(sub);T=s.Matrix.hstack(*bb.nullspace());S=(T.T*D.subs(sub)*T).applyfunc(s.expand)
  assert S[1,2 if branch!='cd' else 3]==2*x[12]**2
  reports.append({'branch':branch,'Schur_entries':[[str(v) for v in row] for row in S.tolist()]})
 # cd: x12=0, gamma=x11*x5=-x10*x8; x10*x5=x11*x8=0 force gamma=0.
 sub={x[13]:0,x[14]:0,x[15]:1,x[12]:0};Sc=D[:5,:5].subs(sub)
 assert Sc[1,2]==x[10]*x[5] and Sc[3,4]==x[11]*x[8]
 assert Sc[1,4]==-g+x[11]*x[5] and Sc[2,3]==g+x[10]*x[8]
 # Missing x5 or x8 yields a free quotient on a,c or b,c respectively.
 for zero,gens in [(x[5],[0,2]),(x[8],[1,2])]:
  rows=[4*i+j for i,j in product(gens,repeat=2)]
  assert F.subs({**sub,g:0,zero:0})[rows,:]==s.zeros(4,16)
 graph=U[:,:4]+Km*B[:4,:].T*A[:4,:4].inv()
 assert graph[:,0].subs({x[9]:0,x[10]:0,x[11]:0,x[12]:0})==s.eye(16)[:,15]
 # ad+bd: exact reduced ideal gives the square obstruction, including all zero cases.
 sub={x[13]:1,x[14]:1,x[15]:0,x[12]:0};T=s.Matrix.hstack(*B[4,:].subs(sub).nullspace());S=(T.T*D.subs(sub)*T).applyfunc(s.expand)
 gb=s.groebner(list(S),g,*x[:12],order='grevlex')
 for p in [x[9],x[5]**2,x[8]**2,x[10]**2,x[11]**2,g-x[10]+x[11]]:assert gb.reduce(p)[1]==0
 # ad: if x8!=0 the elementary zero factors force the actual d^2 branch.
 sub={x[13]:1,x[14]:0,x[15]:0,x[12]:0};ids=[0,1,3,4,5];S=D[ids,ids].subs(sub)
 assert S[4,4]==4*x[5]*x[8] and S[0,2]==x[8]*x[9] and S[2,3]==x[11]*x[8]
 assert s.expand(S[1,3]+g-x[11]*(x[5]-1))==0
 # x8=gamma=0: the quotient on b,c is free.
 rows=[4*i+j for i,j in product([1,2],repeat=2)]
 assert F.subs({**sub,x[8]:0,g:0})[rows,:]==s.zeros(4,16)
 # All nonzero-gamma solutions in the surviving branch, before normalization.
 k=x[11];surv={**sub,x[5]:-1,x[8]:0,x[9]:0,x[10]:0,g:-2*k,x[6]:-x[4],x[7]:-k*x[2],x[1]:-x[4]*x[2]}
 assert S.subs(surv).applyfunc(s.expand)==s.zeros(5)
 # Verify normalized full unipotent action, including its invariant x3.
 p,q,u,v,z=s.symbols('p q u v z');actual=s.eye(4);actual[3,0]=p;actual[3,1]=q;actual[0,2]=u;actual[1,2]=v;actual[3,2]=z
 CF=action(actual);positions=[(0,2),(0,4),(0,5),(1,2),(1,4),(1,5),(2,2),(2,4),(2,5),(3,0),(3,2),(3,4),(3,5),(4,2),(4,4),(4,5)]
 vals=[CF[i,j+5] for i,j in positions]+[CF[5,10]]
 vn=[s.expand(v.subs(surv).subs(k,1)) for v in vals]
 assert vn[2]==x[2]-2*p and vn[4]==q-v+x[4] and vn[3]==x[3]
 assert vn[0]==-2*p*u+p*x[3]-q*q-2*q*x[4]+u*x[2]+x[0]+2*z
 # The diagonal coefficients fix k=1 with d-scale=b-scale, and x3 has weight r/s.
 r,ss,t,ww=s.symbols('r s t w',nonzero=True);CF=action(s.diag(r,ss,ww,t),t*t*r*ss)
 assert s.cancel(CF[4,7]-x[13]*ww/ss)==0 and s.cancel(CF[5,10]-g*ww/t)==0
 assert s.cancel(CF[1,7]-x[3]*r/ss)==0
 examples=[]
 for eps in [0,1]:
  F0=F.subs(normal(eps));R0=s.Matrix.hstack(*F0.columnspace());assert R0.rank()==6
  R=clean_relations(eps);change=s.diag(4,2,4,1);change[1,2]=-1
  assert R0.row_join(s.kronecker_product(change,change)*R).rank()==6
  report={'epsilon':eps,'PBW':PBW_check(R,[0,3,1,2]),'dual':frobenius_report(R)};examples.append(report)
  # Full automorphism groups in clean generators.
  uu,zz=s.symbols('uu zz');N=s.eye(4);N[3,1]=zz;N[0,2]=uu;N[1,2]=zz;N[3,2]=zz*(zz-1)/2
  aut=s.diag(r,ss,ss,ss)*N
  if eps:aut=aut.subs(r,ss)
  image=s.kronecker_product(aut,aut)*R;piv=list(R.T.rref()[1])
  assert (image-R*R[piv,:].inv()*image[piv,:]).applyfunc(s.expand)==s.zeros(16,6)
 report={'status':'PASS','scope':'Complete one-commutator projection U=dV+k(ab): two isolated regular classes.',
  'linear_certificate':certificate(lin),'all_three_commutator_positions':reports,
  'surviving_branch':'actual [a,d], gamma!=0; x5=-1, gamma=-2x11, x6=-x4, x7=-x11*x2, x1=-x4*x2, x8=x9=x10=x12=0',
  'normal_form':'[a,d]=0,[b,a]=ad,[b,d]=-d²,[c,a]=ab,[c,d]=-bd,[c,b]=-dc-epsilon*ad; epsilon=0,1',
  'normalized_unipotent_action':list(map(str,vn)),
  'examples':examples,'automorphisms':'diag(r,s,s,s) times (b->b+z*d,c->c+u*a+z*b+z(z-1)d/2); impose r=s for epsilon=1.',
  'limitations':['Other five-dimensional projections, including U=dV+k(a²), remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_split_conic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: split-conic-base one-commutator projection; all branches, two PBW regular classes and full automorphism groups')
if __name__=='__main__':main()
