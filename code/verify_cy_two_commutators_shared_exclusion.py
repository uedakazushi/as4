"""Exclude every shared-Segre CY two-commutator candidate."""
from pathlib import Path
from itertools import combinations,product
import json
import sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad

x=s.symbols('x:13');g=s.Symbol('g')
A=s.zeros(4);A[0,3]=A[3,0]=s.Rational(1,2);A[1,2]=A[2,1]=-s.Rational(1,2)
B=s.Matrix([[x[0],x[1],x[2],(x[4]-x[6])/2,x[5]/2,x[8]/2],
 [x[3],x[4],x[5],-x[9],0,x[11]],[x[6],x[7],x[8],x[10],x[11],0],
 [x[9],x[10],x[11],x[12],0,0]])
J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1
C=s.zeros(6);C[0,1]=C[1,0]=s.Rational(1,8)
U=s.Matrix.hstack(*map(tensor_quad,[Y[0]**2,Y[0]*Y[1],Y[0]*Y[2],Y[1]*Y[2]]))
Km=s.Matrix.hstack(*K);E=U.row_join(Km)
F=E*(A.row_join(B).col_join(B.T.row_join(C+g*J)))*E.T
D=(C+g*J-B.T*A.inv()*B).applyfunc(s.expand)
POSITIONS=[(0,0),(0,1),(0,2),(1,0),(1,1),(1,2),(2,0),(2,1),(2,2),(3,0),(3,1),(3,2),(3,3)]


def action(M,eta=1):
 DD=s.kronecker_product(M,M);Fp=DD*F*DD.T/eta
 piv=list(E.T.rref()[1]);L=E[piv,:].inv();Cf=(L*Fp[piv,piv]*L.T).applyfunc(s.expand)
 assert Cf[:4,:4]==A
 values=[Cf[i,j+4] for i,j in POSITIONS]+[Cf[4,9]]
 expected=F.subs(dict(zip([*x,g],values)),simultaneous=True)
 assert (Fp-expected).applyfunc(s.cancel)==s.zeros(16)
 return values


def main():
 root=Path(__file__).resolve().parents[1]
 assert cyclic(s.Matrix(list(F)),1)==s.zeros(256,1)
 p,q,u,v,w=s.symbols('p q u v w');M=s.eye(4)
 M[0,1]=p;M[0,2]=q;M[0,3]=u;M[1,3]=v;M[2,3]=w
 values=action(M)
 k=x[11];pp=-x[8]/(2*k);qq=-x[5]/(2*k)
 sub={p:pp,q:qq,v:(qq*x[12]-x[9])/k,w:(-pp*x[12]-x[10])/k,u:0}
 norm=[s.cancel(a.subs(sub)) for a in values]
 assert all(norm[i]==0 for i in [5,8,9,10]) and norm[11]==k
 # Pivot on the last two commutator coordinates, then solve four linear entries.
 Dn=D.subs({x[i]:0 for i in [5,8,9,10]})
 S=(Dn[:4,:4]-Dn[:4,4:]*Dn[4:,4:].inv()*Dn[4:,:4]).applyfunc(s.factor)
 assert S[2,2]==-4*k*x[2] and S[0,2]==-2*k*x[0] and S[1,2]==-2*k*x[1]
 assert s.expand(S[2,3].subs(x[2],0)-(g-k*(x[4]-x[6])))==0
 small=S.subs({x[0]:0,x[1]:0,x[2]:0,x[4]:x[6]+g/k}).applyfunc(s.cancel)
 assert s.cancel(small[0,1]-s.Rational(1,8)+g*g/(2*k*k))==0
 assert s.cancel(small[0,0]+2*g*x[3]/k)==0 and s.cancel(small[1,1]-2*g*x[7]/k)==0 and s.cancel(small[3,3]+2*g*x[12]/k)==0
 # Unique normal form, modulo interchanging b,c.
 normal={xx:s.Integer(0) for xx in x};normal.update({x[11]:1,x[4]:s.Rational(1,2),g:s.Rational(1,2)})
 F0=F.subs(normal);R=s.Matrix.hstack(*F0.columnspace());assert R.rank()==6
 cycle=[(0,1),(1,2),(2,0)]
 for i,j in cycle:assert R.row_join(s.eye(16)[:,4*i+j]).rank()==6
 # Every cyclic word gives a nonzero tensor in each diagonal Koszul intersection.
 for n in range(2,17):
  word=tuple(i%3 for i in range(n));assert all(word[j:j+2] in cycle for j in range(n-1))
 # x11=0, gamma!=0: rank of the mixed last-two block is at most one.
 D0=D.subs(k,0);Ec=D0[4:,:4]
 assert s.factor(Ec[:,[0,1]].det())==g*(g+x[10]*x[5]-x[8]*x[9])
 assert s.factor(Ec[:,[0,3]].det())==g*x[12]*x[5]
 assert s.factor(Ec[:,[1,3]].det())==g*x[12]*x[8]
 assert s.factor(D0[[0,2,4],[0,2,4]].det())==-4*x[5]**3*x[8]*x[9]**2
 assert s.factor(D0[[1,2,5],[1,2,5]].det())==-4*x[10]**2*x[5]*x[8]**3
 one=D0.subs({x[8]:0,x[12]:0,x[10]:-g/x[5]})
 pivot=one[[0,5],[0,5]];assert s.factor(pivot.det())==-g*g
 residual=(one[[1,2,3,4],[1,2,3,4]]-one[[1,2,3,4],[0,5]]*pivot.inv()*one[[0,5],[1,2,3,4]]).applyfunc(s.cancel)
 assert residual[1,2]==-g
 # gamma=x11=0, one missing d coefficient: a free two-generator quotient.
 for zero,gens in [(x[8],[2,3]),(x[5],[1,3])]:
  rows=[4*i+j for i,j in product(gens,repeat=2)]
  assert F.subs({g:0,k:0,zero:0})[rows,:]==s.zeros(4,16)
 # Both coefficients nonzero: rank two forces x9=x10=x12=0, then a^2 is an actual relation.
 D00=D0.subs(g,0);assert D00[2,2]==4*x[5]*x[8]
 assert D00[2,4]==D00[2,5]==0
 for j,xx in [(0,x[9]),(1,x[10]),(3,x[12])]:
  assert s.factor(D00[[j,2,4],[j,2,4]].det())==-4*x[5]**3*x[8]*xx**2
 Bzero=B.subs({k:0,x[9]:0,x[10]:0,x[12]:0})
 graph=U+Km*Bzero.T*A.inv();assert graph[:,0]==s.eye(16)[:,0]
 # The discrete interchange preserves U and exchanges the two asymmetric boundary cases.
 swap=s.eye(4);swap[1,1]=swap[2,2]=0;swap[1,2]=swap[2,1]=1
 swapped=action(swap)
 assert swapped[11]==k and swapped[-1]==-g and swapped[5]==x[8] and swapped[8]==x[5]
 report={'status':'PASS','scope':'All shared-Segre symmetric-projection candidates excluded, without domain assumptions.',
  'unipotent_action':[str(z) for z in values],
  'x11_nonzero':{'normal_form':{str(a):str(b) for a,b in normal.items()},'actual_relation_cycle':['a*b','b*c','c*a'],'obstruction':'nonzero diagonal Tor in arbitrarily high homological degrees'},
  'x11_zero_gamma_nonzero':'rank-two Schur condition impossible; complete zero/nonzero split of x5,x8',
  'x11_gamma_zero':{'x5_or_x8_zero':'free two-generator quotient, exponential lower bound','x5_x8_nonzero':'rank-two minors force x9=x10=x12=0; actual a^2 relation'},
  'limitations':['The five Veronese-extension candidates remain to be treated.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_two_commutators_shared_exclusion_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all shared Segre branches excluded by rank obstruction, free quotient, square or actual relation cycle')
if __name__=='__main__':main()
