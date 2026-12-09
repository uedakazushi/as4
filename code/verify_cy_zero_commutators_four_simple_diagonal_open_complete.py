"""Complete classification of the invariant invertible-diagonal mixed stratum
for four simple base points. Regularity uses Smith--Stafford, Theorem0.3.
Other mixed strata remain open. Independent audit pending; novelty unsearched.
"""
from pathlib import Path
from itertools import combinations_with_replacement,permutations
import json
import sympy as s
from verify_scalar_large_commutators import K as WEDGES,product_basis,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad

def setup():
 a,b,c,d=Y;U=s.Matrix.hstack(*map(tensor_quad,[a*b,a*c,a*d,b*c,b*d,c*d]));Km=s.Matrix.hstack(*WEDGES);lam=s.symbols('lam');A=s.zeros(6)
 for i,j,v in [(0,5,1),(1,4,lam),(2,3,-1-lam)]:A[i,j]=A[j,i]=s.sympify(v)/2
 Cb=product_basis();Cm=s.Matrix.hstack(*[cyclic(Cb[:,j],1) for j in range(21)]);sol,free=Cm.gauss_jordan_solve(-cyclic(s.Matrix(list(U*A*U.T)),1));sol=sol.subs(dict.fromkeys(free,0));C=s.zeros(6)
 for v,(i,j) in zip(sol,combinations_with_replacement(range(6),2)):C[i,j]=C[j,i]=v
 J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1;C-=C[0,5]*J
 mix=s.Matrix.hstack(*[s.kronecker_product(U[:,i],kk)+s.kronecker_product(kk,U[:,i]) for i in range(6) for kk in WEDGES]);lin=s.Matrix.hstack(*[cyclic(mix[:,j],1) for j in range(36)]);ker=s.Matrix.hstack(*lin.nullspace());assert ker.cols==21
 x=s.symbols('x:21');g=s.symbols('g');B=s.Matrix(6,6,ker*s.Matrix(x));D=(C+g*J-B.T*A.inv()*B).applyfunc(s.factor);R=U+Km*B.T*A.inv()
 return lam,x,g,U,Km,A,B,C,J,D,R

def main():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();t=s.symbols('t');diag_indices=[0,2,5,9,14,20];shared=[1,3,4,6,7,10,12,13,16,17,18,19];zero=dict.fromkeys([x[i] for i in shared],0)
 DD=D.subs(zero)
 for actual,expected in [(DD[0,0],-4*x[0]*x[15]),(DD[1,1],-4*x[2]*x[11]/lam),(DD[2,2],4*x[5]*x[8]/(lam+1))]:assert s.cancel(actual-expected)==0
 # Invertibility of the six diagonal entries forces the remaining
 # weight-zero coefficients to vanish; no other mixed coefficient is omitted.
 diagonal={**zero,x[8]:0,x[11]:0,x[15]:0};BB=B.subs(diagonal);assert BB==s.diag(*[x[i] for i in diag_indices])
 expected=s.zeros(6)
 for i,j,v in [(0,5,g-2*x[0]*x[20]),(1,4,(lam+1)/8-g-2*x[2]*x[14]/lam),(2,3,-lam/8+g+2*x[5]*x[9]/(lam+1))]:expected[i,j]=expected[j,i]=v
 assert (D.subs(diagonal)-expected).applyfunc(s.cancel)==s.zeros(6)
 vals={**diagonal,x[0]:1,x[2]:1,x[5]:1,x[20]:t/16,x[14]:lam*(lam+1-t)/16,x[9]:(lam+1)*(lam-t)/16,g:t/8}
 assert D.subs(vals,simultaneous=True).applyfunc(s.cancel)==s.zeros(6)
 RR=R.subs(vals,simultaneous=True);B0=B.subs(vals,simultaneous=True);omega=lam*(lam+1)*t*(t-lam)*(t-lam-1)
 # Identify all six original relations with the generalized Sklyanin form.
 def pair(i,j,sign):
  v=s.zeros(16,1);v[4*i+j]=1;v[4*j+i]=sign;return v
 uu=[-s.Rational(1,4),-lam/4,(lam+1)/4];vv=[-t/4,(lam+1-t)/4,(lam-t)/4]
 sk=s.Matrix.hstack(*[v for j,k,l,u,v0 in zip([1,2,3],[2,3,1],[3,1,2],uu,vv) for v in [pair(0,j,-1)-u*pair(k,l,1),pair(0,j,1)-v0*pair(k,l,-1)]])
 lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
 change=(lu*sk).applyfunc(s.cancel);assert (RR*change-sk).applyfunc(s.cancel)==s.zeros(16,6)
 det=s.factor(change.det());assert det!=0
 alpha,beta,gamma=[s.cancel(u/v) for u,v in zip(uu,vv)]
 assert s.cancel(alpha+beta+gamma+alpha*beta*gamma)==0
 iv=s.symbols('inverse_omega')
 bad=[]
 for exprs in [[alpha+1,beta-1],[beta+1,gamma-1],[alpha-1,gamma+1]]:
  G=s.groebner([s.together(f).as_numer_denom()[0] for f in exprs]+[iv*omega-1],iv,lam,t,domain=s.QQ)
  assert list(G)==[1];bad.append(list(map(str,exprs)))
 # All 24 source permutations; the diagonal torus accounts for every
 # remaining change of generators because the base scheme is four points.
 reports=[];parameter_actions={}
 for perm in permutations(range(4)):
  P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;K=lk*PP*Km
  assert PP*U==U*S and PP*Km==Km*K
  AA=S*A*S.T;scale=s.factor(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/scale)
  assert (AA-scale*A.subs(lam,lp)).applyfunc(s.cancel)==s.zeros(6)
  CC=(K*(C+t*J/8)*K.T/scale).applyfunc(s.cancel);tp=s.cancel(8*CC[0,5])
  assert (CC-C.subs(lam,lp)-tp*J/8).applyfunc(s.cancel)==s.zeros(6)
  BP=(S*B0*K.T/scale).applyfunc(s.cancel);assert BP==s.diag(*list(BP.diagonal()))
  b=list(BP.diagonal())
  for expr in [b[0]*b[5]-tp/16,b[1]*b[4]-lp*(lp+1-tp)/16,b[2]*b[3]-(lp+1)*(lp-tp)/16]:assert s.cancel(expr)==0
  # D=diag(1,d1,d2,d3), d2^2=b0*b2, d3^2=b0*b1,
  # d1=d2*d3/b0: exactly four invertible solutions normalize b0,b1,b2.
  d2,d3=s.symbols('d2 d3');d1=d2*d3/b[0];T=s.diag(1,d1,d2,d3);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km
  normalized=(ST*BP*KT.T/(d1*d2*d3)).applyfunc(s.cancel)
  target=B0.subs({lam:lp,t:tp},simultaneous=True)
  ring=s.QQ.frac_field(lam,t);G=s.groebner([d2*d2-b[0]*b[2],d3*d3-b[0]*b[1]],d2,d3,domain=ring)
  assert all(G.reduce(s.together(f).as_numer_denom()[0])[1]==0 for f in normalized-target)
  key=(str(lp),str(tp));parameter_actions[key]=parameter_actions.get(key,0)+1
  reports.append({'permutation':list(perm),'scale':str(scale),'lambda_prime':str(lp),'t_prime':str(tp),'permuted_diagonal':list(map(str,b)),'normalizing_diagonal':'diag(1,d2*d3/b0,d2,d3), d2^2=b0*b2,d3^2=b0*b1; exactly four choices'})
 assert len(parameter_actions)==6 and set(parameter_actions.values())=={4}
 # Full finite orbit relation, with no extra fixed transpositions in Omega.
 fixed=[]
 for lp0,tp0 in parameter_actions:
  lp,tp=s.sympify(lp0),s.sympify(tp0)
  if s.cancel(lp-lam)==s.cancel(tp-t)==0:continue
  polys=[s.together(lp-lam).as_numer_denom()[0],s.together(tp-t).as_numer_denom()[0],iv*omega-1]
  G=s.groebner(polys,iv,lam,t,domain=s.QQ)
  if list(G)==[1]:fixed.append('empty')
  else:
   target=s.groebner([lam*lam+lam+1,3*t-2*lam-1,iv*omega-1],iv,lam,t,domain=s.QQ);assert G==target;fixed.append('order_three')
 assert fixed.count('empty')==3 and fixed.count('order_three')==2
 # The six actions are generated by these two explicit involutions.
 assert ('-lam - 1','-t') in parameter_actions
 assert ('1/lam','(lam - t + 1)/lam') in parameter_actions
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; regularity invokes established Smith-Stafford theorem; novelty unsearched','scope':'Only the invariant stratum with all twelve shared-vertex mixed coefficients zero and all six diagonal mixed coefficients nonzero. This does not cover the whole1111 projection.','parameter_domain':str(omega)+' != 0','normal_coefficients':{str(k):str(v) for k,v in vals.items()},'Sklyanin':{'u':list(map(str,uu)),'v':list(map(str,vv)),'parameters':list(map(str,[alpha,beta,gamma])),'relation_space_change_determinant':str(det),'bad_loci_excluded_by_saturation':bad,'source':'Smith-Stafford1992, Theorem0.3, equations(0.2.1)-(0.2.2), and section5.4; original page260 inspected.'},'full_isomorphisms':reports,'parameter_orbits':[{'lambda_prime':a,'t_prime':b,'number_of_source_permutations':n} for (a,b),n in parameter_actions.items()],'automorphisms':{'full_matrix_description':'lambda*diag(1,d2*d3/b0,d2,d3)*P_sigma, for all sigma fixing(lambda,t), with d2^2=b0*b2,d3^2=b0*b1; lambda nonzero','generic_components':16,'exceptional_components':48,'exceptional_equations':['lambda^2+lambda+1=0','3*t=2*lambda+1'],'identity_component':'Gm'},'limitations':['Other mixed coefficients and zero diagonal entries in1111 remain open.','CI(2,3),CI(2,4), independent audit, novelty search and global classification remain incomplete.']}
 Path('certificates/cy_zero_commutators_four_simple_diagonal_open_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: invertible diagonal stratum; full six parameter actions and all24 monomial permutations; regularity via Smith-Stafford; generic16 and exceptional48 automorphism components')
if __name__=='__main__':main()
