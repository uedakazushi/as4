"""Complete gamma=1/8 transverse chart, including uniform exclusion of resonant boundaries."""
from pathlib import Path
from itertools import product
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic
from verify_cy_two_commutators_disjoint_segre import PBW_check

x=s.symbols('x:15');g,k=s.symbols('g k');a,b,c,d=Y
U=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,a*b]));Km=s.Matrix.hstack(*K);E=U.row_join(Km)
A=s.zeros(4);A[0,3]=A[3,0]=s.Rational(1,2);A[1,2]=A[2,1]=-s.Rational(1,2);AA=s.diag(A,0)
J=s.zeros(6)
for i,j,v in [(0,5,1),(1,4,-1),(2,3,1)]:J[i,j]=J[j,i]=v
C=s.zeros(6);C[1,4]=C[4,1]=s.Rational(1,8);C[2,3]=C[3,2]=-s.Rational(1,8)
B=s.Matrix([[x[10],x[0],x[1],x[3],x[14]+x[5],0],[x[11],x[1],x[2],x[5],x[6],0],
 [-x[12],x[3],x[14]+x[5],x[4],x[7],0],[-x[13],x[5],x[6],x[7],x[8],0],list(x[9:15])])
F=E*(AA.row_join(B).col_join(B.T.row_join(C+g*J)))*E.T
D=(C+g*J-B[:4,:].T*A.inv()*B[:4,:]).applyfunc(s.expand)
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*B[4,:].T,U[:,4]+g/x[14]*K[0])

def normal(j,parameter=k):
 out={v:s.Integer(0) for v in x};out.update({x[14]:s.sympify(parameter),g:s.Rational(1,8)})
 if j>=1:out[x[0]]=1
 if j==2:out[x[4]]=1
 return out

def symbolic_relation_rank(RR,degree,variables):
 domain=s.QQ.frac_field(*variables);words=list(product(range(4),repeat=degree));index={w:i for i,w in enumerate(words)};data={};row=0
 for pos in range(degree-1):
  for pre in product(range(4),repeat=pos):
   for post in product(range(4),repeat=degree-pos-2):
    for j in range(6):
     data[row]={index[pre+(i,l)+post]:domain.from_sympy(s.expand(RR[4*i+l,j])) for i,l in product(range(4),repeat=2) if RR[4*i+l,j]!=0};row+=1
 M=DomainMatrix(data,(row,4**degree),domain);_,piv=M.rref(method='GJ')
 return {'coefficient_field':str(domain),'matrix_shape':[row,4**degree],'generic_rank':len(piv),'pivot_columns':list(piv),'uniform_dimension_lower_bound':4**degree-len(piv)}

def main():
 root=Path(__file__).resolve().parents[1]
 assert cyclic(s.Matrix(list(F)),1)==s.zeros(256,1)
 sub={x[i]:0 for i in [1,2,5,6,7,8]};sub.update({x[14]:k,g:s.Rational(1,8)})
 H=B[:4,1:5].subs(sub);assert H.T*(2*A)*H==s.zeros(4)
 bb=B[4,:].subs(sub);target=s.zeros(6)
 for i in range(6):target[0,i]+=bb[i]/(8*k);target[i,0]+=bb[i]/(8*k)
 residual=(D.subs(sub)-target).applyfunc(s.factor)
 assert s.cancel(residual[0,2]-x[11]*(16*k*k-1)/(8*k))==0
 assert s.cancel(residual[0,4]-x[13]*(16*k*k-1)/(8*k))==0
 # Complete residual solution, with the two resonant free parameters retained.
 sol={x[10]:16*k*(x[0]*x[13]+x[11]*x[3]),x[12]:16*k*(x[11]*x[4]+x[13]*x[3])}
 sol[x[9]]=s.expand(16*k*(sol[x[10]]*x[13]-x[11]*sol[x[12]]))
 rem=residual.subs(sol,simultaneous=True).applyfunc(s.factor)
 assert rem.subs(k,s.Rational(1,4))==s.zeros(6)
 # Parameter action for all diagonal first blocks and upper triangular second blocks.
 r,t,q,w,v=s.symbols('r t q w v',nonzero=True);P=s.diag(r,t);Q=s.Matrix([[q,v],[0,w]]);G=s.kronecker_product(P,Q)
 Hp=(G*H*G.T/(r*t*q*w)).applyfunc(s.cancel)
 assert s.cancel(Hp[0,0]-r*q*x[0]/(t*w))==0
 assert s.cancel(Hp[2,2]-t*q*x[4]/(r*w))==0
 assert s.cancel(Hp[0,2]-q*x[3]/w-k*v/w)==0
 # A uniform six-column relation basis; its coordinate minor is -k, including every boundary parameter.
 RC=s.zeros(11,6);RC[:4,:4]=s.eye(4);RC[5:,:4]=B[:4,:].T*A.inv();RC[5:,4]=B[4,:].T;RC[4,5]=1;RC[5,5]=g/x[14]
 assert (E*RC-R).applyfunc(s.cancel)==s.zeros(16,6)
 assert s.cancel(RC[[0,1,2,3,4,10],:].det()+x[14])==0
 # Nonresonant normal forms are all regular, without a generic-only argument.
 reports=[]
 for j in [0,1,2]:
  FF=F.subs(normal(j));RR=R.subs(normal(j));pbw=PBW_check(RR,[0,1,2,3])
  W=s.Matrix(4,64,list(FF));minor=s.factor(W[:,[27,11,7,6]].det())
  assert s.expand(minor+(4*k-1)*(4*k+1)**3/4096)==0
  lead=[4,8,12,9,13,14];RN=(RR*RR[lead,:].inv()).applyfunc(s.cancel)
  assert (FF-RN*FF[lead,:]).applyfunc(s.cancel)==s.zeros(16)
  reports.append({'j':j,'PBW':pbw,'first_flattening_minor':str(minor)})
 # Full automorphism groups (k!=0 prevents first-block interchange).
 def test(j,P,Q):
  FF=F.subs(normal(j));G=s.diag(P,Q);TT=s.kronecker_product(G,G)
  assert (TT*FF*TT.T-P.det()*Q.det()*FF).applyfunc(s.cancel)==s.zeros(16)
 test(0,s.diag(r,t),s.diag(q,w));test(1,s.diag(r,t),s.diag(t*w/r,w))
 for e in [1,-1]:test(2,s.diag(e*t,t),s.diag(e*w,w))
 swap=s.Matrix([[0,1],[1,0]])
 for j,Q in [(0,s.eye(2)),(2,s.diag(-1,1))]:
  G=s.diag(swap,Q);TT=s.kronecker_product(G,G)
  assert (TT*F.subs(normal(j))*TT.T-G.det()*F.subs(normal(j,-k))).applyfunc(s.expand)==s.zeros(16)
 # Uniform boundary obstruction: matrices have polynomial entries in z1,z3.
 # Their generic rank is an upper bound after every specialization, without exceptions.
 z1,z3=s.symbols('z1 z3');boundary=[]
 for s0,s4,n,expected in [(0,0,3,42),(1,0,3,43),(0,1,3,43),(1,1,4,219)]:
  ss={v:s.Integer(0) for v in x};ss.update({x[14]:s.Rational(1,4),g:s.Rational(1,8),x[0]:s0,x[4]:s4,x[11]:z1,x[13]:z3,
    x[10]:4*s0*z3,x[12]:4*s4*z1,x[9]:16*(s0*z3*z3-s4*z1*z1)})
  RR=R.subs(ss);assert all(s.denom(s.cancel(v)).free_symbols==set() for v in RR)
  result=symbolic_relation_rank(RR,n,[z1,z3]);assert result['generic_rank']==expected
  result.update({'s0':s0,'s4':s4,'degree':n});boundary.append(result)
 report={'status':'PASS','scope':'U=<ac,ad,bc,bd,ab>, nonzero cd commutator coefficient k, gamma=1/8.',
 'normal_forms':reports,'parameter_domain':'k!=0,+1/4,-1/4','isomorphisms':'j=0,2: k~ -k; j=1: exact equality of k. Different j are not isomorphic.',
 'full_automorphisms':{'j0':'diag(r,t,q,w), all four entries nonzero','j1':'diag(r,t,q,w), r*q=t*w','j2':'diag(e*t,t,e*w,w), e=+1 or -1'},
 'resonant_boundary_uniform_rank_certificates':boundary,
 'boundary_conclusion':'At k=+-1/4 every candidate has dim A3>=21 or dim A4>=37, so none has Hilbert series (1-t)^-4.',
 'limitations':['The gamma!=1/8 transverse chart remains.','Other marked projections, rank-five systems, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_segre_split_isotropic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: isotropic split-Segre transverse chart; three families, full automorphisms and uniform resonant-boundary exclusion')
if __name__=='__main__':main()
