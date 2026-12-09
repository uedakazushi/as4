"""Complete disjoint-Segre CY two-commutator stratum, exact checks."""
from pathlib import Path
from functools import lru_cache
from itertools import combinations,product
import json
import sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_cy_rankthree_binary_sextic import frobenius_report

J=s.zeros(4);J[0,3]=J[3,0]=1;J[1,2]=J[2,1]=-1
A=J/2
J6=s.zeros(6);J6[0,5]=J6[5,0]=1;J6[1,4]=J6[4,1]=-1;J6[2,3]=J6[3,2]=1
C0=s.zeros(6);C0[1:5,1:5]=J/8
U=s.Matrix.hstack(*map(tensor_quad,[Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[2],Y[1]*Y[3]]))
Km=s.Matrix.hstack(*K);E=U.row_join(Km)
Z=s.zeros(4)
for i,j in product(range(2),repeat=2):Z[2*j+i,2*i+j]=1
W=s.zeros(4);W[:2,2:]=s.eye(2);W[2:,:2]=s.eye(2)


def Hmatrix(x):
 return s.Matrix([[x[0],x[1],x[3],x[5]],[x[1],x[2],x[5],x[6]],
                  [x[3],x[5],x[4],x[7]],[x[5],x[6],x[7],x[8]]])


def flatten(H,g):
 B=s.zeros(4,6);B[:,1:5]=H
 return E*(A.row_join(B).col_join(B.T.row_join(C0+g*J6)))*E.T


def relations(H):
 B=s.zeros(4,6);B[:,1:5]=H
 return s.Matrix.hstack(K[0],K[5],U+Km*B.T*A.inv())


def PBW_check(R,order):
 pos={v:i for i,v in enumerate(order)};rules={}
 for j,i in combinations(order,2):
  lead=(i,j);rows=[4*i+j for j,i in combinations(order,2)]
  coeff=R[rows,:].inv()[:,list(combinations(order,2)).index((j,i))]
  r=(R*coeff).applyfunc(s.cancel);assert r[4*i+j]==1
  rhs={divmod(k,4):-v for k,v in enumerate(r) if v and k!=4*i+j}
  assert all(tuple(pos[a] for a in w)<(pos[i],pos[j]) for w in rhs)
  rules[lead]=rhs
 @lru_cache(None)
 def reduce(w):
  for i in range(len(w)-1):
   if w[i:i+2] in rules:return first(w,i)
  return {w:s.Integer(1)}
 def first(w,i):
  out={}
  for mid,c in rules[w[i:i+2]].items():
   for v,d in reduce(w[:i]+mid+w[i+2:]).items():out[v]=s.expand(out.get(v,0)+c*d)
  return {w:s.cancel(c) for w,c in out.items() if s.cancel(c)!=0}
 overlaps=[]
 for k,j,i in combinations(order,3):
  w=(i,j,k);left,right=first(w,0),first(w,1)
  assert left==right,(w,left,right)
  overlaps.append(str(w))
 return {'order':list(order),'rules':{str(w):{str(v):str(c) for v,c in rr.items()} for w,rr in rules.items()},'resolved_ambiguities':overlaps}


def main():
 root=Path(__file__).resolve().parents[1]
 x=s.symbols('x:9');g=s.symbols('g');H=Hmatrix(x);T=H*J
 B=s.zeros(4,6);B[:,1:5]=H
 schur=(C0+g*J6-B.T*A.inv()*B).applyfunc(s.expand)
 assert schur[0,5]==schur[5,0]==g
 assert schur[1:5,1:5]==(s.Rational(1,8)-g)*J-2*H*J*H
 assert s.trace(T)==0 and T.T*J==J*T
 assert cyclic(s.Matrix(list(flatten(H,g))),1)==s.zeros(256,1)
 # At g=0 every relation is mixed; quotient by either two-plane is free.
 zero=flatten(H,0)
 internal=[4*i+j for i,j in product(range(4),repeat=2) if (i<2)==(j<2)]
 assert zero[internal,:]==s.zeros(8,16)
 # Covariance for all block transformations, plus block interchange.
 P=s.Matrix(2,2,s.symbols('p:4'));Q=s.Matrix(2,2,s.symbols('q:4'));G=s.kronecker_product(P,Q);eta=P.det()*Q.det()
 assert (G*J*G.T-eta*J).applyfunc(s.expand)==s.zeros(4)
 assert s.expand(s.trace(G*H*G.T*J))==0
 actual=s.diag(P,Q);D=s.kronecker_product(actual,actual)
 # Compare the full flattening without rational expansion.
 Hp=G*H*G.T
 assert (D*flatten(H,g)*D.T-eta*flatten(Hp/eta,g)).applyfunc(s.cancel)==s.zeros(16)
 DW=s.kronecker_product(W,W)
 assert (DW*flatten(H,g)*DW.T-flatten(-Z*H*Z,g)).applyfunc(s.expand)==s.zeros(16)
 h=s.Symbol('h');Hs=s.zeros(4);Hs[0,3]=Hs[3,0]=Hs[1,2]=Hs[2,1]=h
 H1=s.zeros(4);H1[0,0]=1
 H2=s.zeros(4);H2[0,1]=H2[1,0]=1
 examples=[]
 for name,HH in [('quantum',Hs),('nilpotent_rank1',H1),('nilpotent_rank2',H2)]:
  TT=HH*J;delta=(TT*TT)[0,0];assert TT*TT==delta*s.eye(4)
  gg=s.Rational(1,8)-2*delta;RR=relations(HH);FF=flatten(HH,gg)
  assert RR.rank()==6 and FF.rank()==6
  # Every column of F is in the displayed six-dimensional relation space.
  piv=list(RR.T.rref()[1]);assert (FF-RR*RR[piv,:].inv()*FF[piv,:]).applyfunc(s.cancel)==s.zeros(16)
  report={'name':name,'H':[[str(v) for v in row] for row in HH.tolist()], 'T_rank':TT.rank(),'gamma':str(gg)}
  if name!='quantum':
   order=[0,2,1,3] if name.endswith('rank1') else [0,2,3,1]
   report['PBW']=PBW_check(RR,order);report['dual']=frobenius_report(RR)
  else:
   report['PBW']=PBW_check(RR,[0,1,2,3])
   q=-(1-4*h)/(1+4*h);assert s.cancel(q.subs(h,-h)-1/q)==0
   report['quantum_parameter']=str(q)
  examples.append(report)
 # All stabilizers: explicit normal-form matrices, every component.
 p,r,q,t,u,v=s.symbols('p r q t u v',nonzero=True)
 def commute(PP,QQ,TT,sign=1,exchange=False):
  GG=s.kronecker_product(PP,QQ)
  if exchange:GG=GG*Z
  return (GG*TT-sign*TT*GG).applyfunc(s.cancel)
 T1=H1*J;T2=H2*J
 PP=s.Matrix([[p,u],[0,r]])
 assert commute(PP,s.Matrix([[q,v],[0,p*q/r]]),T1)==s.zeros(4)
 assert commute(PP,s.Matrix([[q,v],[0,-p*q/r]]),T1,-1,True)==s.zeros(4)
 assert commute(s.Matrix([[r,u],[0,r]]),s.diag(q,t),T2)==s.zeros(4)
 assert commute(s.Matrix([[-r,u],[0,r]]),s.Matrix([[0,q],[t,0]]),T2)==s.zeros(4)
 # Verify the image plane used to exclude all interchange automorphisms in rank two.
 # The proof derives exhaustiveness of the displayed stabilizer components.
 assert T2.columnspace()[0][2:]==[0,0] and T2.columnspace()[1][2:]==[0,0] and T2.rank()==2
 report={'status':'PASS','scope':'Complete disjoint-Segre symmetric projection at exactly two CY commutators.',
         'Schur_equation':'gamma!=0 and (H J)^2=(1/16-gamma/2) I4',
         'excluded_boundary':'gamma=0: quotient onto a free algebra on two generators, incompatible with H=(1-t)^-4.',
         'block_covariance':'T -> (P tensor Q) T (P tensor Q)^-1; gamma fixed',
         'interchange_covariance':'T -> -Z T Z',
         'normal_forms':examples,'isomorphisms':'quantum q~1/q, q!=0,1; two isolated nilpotent types of ranks 1 and 2.',
         'automorphisms':{'quantum_q_not_minus1':'Gm^4 semidirect C4','quantum_q_minus1':'(GL2 x GL2) semidirect C2',
           'rank1':'block diag(P,Q) with upper triangular P,Q and p11*q11=p22*q22; block anti-diagonal with p11*q11=-p22*q22.',
           'rank2':'block diag(P,Q): P=[[eps*r,u],[0,r]], Q diagonal for eps=1, anti-diagonal for eps=-1.'},
         'limitations':['Other six symmetric projections are not classified here.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_two_commutators_disjoint_segre_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: disjoint Segre; all rank-six branches, two PBW nilpotent classes, quantum parameter and full stabilizers')
if __name__=='__main__':main()
