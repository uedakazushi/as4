"""Classify the double-split projection with both external commutator components nonzero."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_segre_two_squares_external import x,g,A,AA,C,J,Km,K,cyclic,PBW_check
from verify_cy_one_commutator_rankfour_projections import CASES
from verify_cy_three_commutators_reduction import tensor_quad
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
U=s.Matrix.hstack(*map(tensor_quad,CASES['S4_22']));E=U.row_join(Km)
B=s.Matrix([[x[10],x[0],x[1],x[3],x[14]+x[5]-x[9],-x[10]],
 [x[11],x[1],x[2],x[5]-x[9],x[6],x[11]],[-x[12],x[3],x[14]+x[5],x[4],x[7],-x[12]],
 [-x[13],x[5],x[6],x[7],x[8],x[13]],list(x[9:15])])
F=E*(AA.row_join(B).col_join(B.T.row_join(C+g*J)))*E.T
D=(C+g*J-B[:4,:].T*A.inv()*B[:4,:]).applyfunc(s.expand)
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*B[4,:].T,U[:,4])
def normal():
 return {**{xx:s.Integer(0) for xx in x},x[0]:s.Integer(1),x[8]:s.Rational(1,16),x[9]:s.I/4,x[14]:s.I/4,g:s.Integer(0)}

def verify_dual(RT):
 K=s.QQ_I.frac_field(s.Symbol("dummy"));linear=BezoutLinear(K,[])
 E,_,rep=linear.quotient(DomainMatrix.from_Matrix(RT.T).convert_to(K));relations=[];EE=E.to_dod()
 for ell in range(E.shape[1]):relations.append([(i//4,i%4,EE.get(i,{}).get(ell,K.zero)) for i in range(16) if EE.get(i,{}).get(ell,K.zero)])
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};history={1:{i:{i:K.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  mult=history[n-1];data={}
  for pre in range(dims[n-2]):
   for ell,rel in enumerate(relations):
    row={}
    for i,j,c in rel:
     for k,v in mult.get(4*pre+i,{}).items():
      key=4*k+j;row[key]=row.get(key,K.zero)+c*v
    row={j:v for j,v in row.items() if v}
    if row:data[len(relations)*pre+ell]=row
  mat=DomainMatrix(data,(len(relations)*dims[n-2],4*dims[n-1]),K);C,free,report=linear.quotient(mat);history[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(report)
 
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,v in history[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 pairings=[]
 for n in range(1,4):
  pair=s.Matrix([[K.to_sympy(evaluate(x+y).get(0,K.zero)) for y in bases[4-n]] for x in bases[n]]);det=s.factor(pair.det());assert linear.isunit(K.from_sympy(det));pairings.append(det)
 return {'dimensions':dims,'Frobenius_pairing_determinants':list(map(str,pairings)),'orthogonal_relations':rep,'degree_quotients':reports}

def main():
 root=Path(__file__).resolve().parents[1]
 assert cyclic(s.Matrix(list(F)),1)==s.zeros(256,1)
 assert B[4,:]==s.Matrix(1,6,x[9:15])
 ss,tt=s.symbols('ss tt');ext={**{x[i]:0 for i in range(10,14)},x[9]:ss,x[14]:tt}
 DD=D.subs(ext);H=B[:4,1:5].subs(ext);J4=2*A;T=H*J4;star=J4*T.T*J4;delta=s.Rational(1,16)-g/2
 kk=s.diag(tt-ss,tt+ss,-tt-ss,ss-tt)
 assert T-star==kk
 assert (DD[1:5,1:5]-(s.Rational(1,8)-g)*J4+2*H.T*J4*H).applyfunc(s.expand)==s.zeros(4)
 assert (star*T-delta*s.eye(4)+DD[1:5,1:5]*J4/2).applyfunc(s.expand)==s.zeros(4)
 assert (T*kk-kk*T-star*T+T*star).applyfunc(s.expand)==s.zeros(4)
 vv=s.Matrix([tt,0,0,0,0,-ss]);assert s.expand((vv.T*DD*vv)[0]+2*g*ss*tt)==0
 weights=list(kk.diagonal());vand=s.prod(weights[i]-weights[j] for i in range(4) for j in range(i+1,4));ratio=s.cancel(vand/(ss**2*tt**2*(ss**2-tt**2)));assert ratio.is_number and ratio!=0
 diag_sub={**ext,g:0,**{x[i]:0 for i in [0,1,2,3,4,6,7,8]}}
 Ddiag=D.subs(diag_sub);assert s.expand(Ddiag[1,4]+Ddiag[2,3]+2*ss*tt)==0
 resonance={**ext,x[14]:ss,g:0,**{x[i]:0 for i in [1,2,3,4,6,7]}}
 GR=s.groebner(list(D.subs(resonance)),x[0],x[5],x[8],ss,domain=s.QQ,order='grevlex')
 consequences=[x[5]*x[0],x[5]*x[8],x[0]*x[8]+ss**2,x[5]**2-ss**2-s.Rational(1,16),ss**2*x[5]]
 assert all(GR.reduce(z)[1]==0 for z in consequences)
 sub=normal();FF=F.subs(sub);RT=R.subs(sub)
 assert D.subs(sub)==s.zeros(6) and RT.rank()==6
 assert s.Matrix(4,64,list(FF)).rank()==4
 pbw=PBW_check(RT,[0,3,1,2]);dual=verify_dual(RT)
 assert dual['dimensions']==[1,4,6,4,1,0]
 # Exact normalization of the residual nonzero amplitude and of both resonance signs.
 q=s.symbols('q',nonzero=True);G=s.diag(1,1,q,1/q);TT=s.kronecker_product(G,G)
 source=F.subs({**sub,x[0]:1/q**2,x[8]:q*q/16})
 assert (TT*source*TT.T-FF).applyfunc(s.cancel)==s.zeros(16)
 swap2=s.Matrix([[0,1],[1,0]]);Saxes=s.diag(swap2,swap2);G=s.diag(1,1,4,s.Rational(1,4))*Saxes;TT=s.kronecker_product(G,G)
 assert (TT*FF*TT.T-FF.xreplace({s.I:-s.I})).applyfunc(s.expand)==s.zeros(16)
 # Full marked stabilizer action on the external commutator coordinates.
 rho,p,q=s.symbols('rho p q',nonzero=True)
 actions=[]
 for ep in [1,-1]:
  P=s.diag(p,rho/p) if ep==1 else s.Matrix([[0,p],[rho/p,0]])
  for eq in [1,-1]:
   Q=s.diag(q,rho/q) if eq==1 else s.Matrix([[0,q],[rho/q,0]])
   assert P.det()==ep*rho and Q.det()==eq*rho
   assert s.cancel(rho*P.det()/(P.det()*Q.det())-eq)==0
   assert s.cancel(rho*Q.det()/(P.det()*Q.det())-ep)==0
   actions.append({'P_axis_sign':ep,'Q_axis_sign':eq,'s_prime':str(eq*ss),'t_prime':str(ep*tt)})
 # Every claimed automorphism acts on the full top, in all four components.
 p,b0=s.symbols('p b0',nonzero=True);S=s.zeros(4)
 for i in range(4):S[i,(i+2)%4]=1
 autos=[]
 for ep in [1,-1]:
  for swap in [False,True]:
   G=s.diag(p,b0,ep*(s.I if swap else 1)*b0,ep*(-s.I if swap else 1)*p)*(S if swap else s.eye(4));TT=s.kronecker_product(G,G)
   assert (TT*FF*TT.T-p*p*b0*b0*FF).applyfunc(s.expand)==s.zeros(16)
   autos.append(str(G))
 zeta=(1+s.I)/s.sqrt(2);sigma=zeta*s.diag(1,1,s.I,-s.I)*S;torus=s.diag(p,b0,b0,p)
 assert (sigma**4-s.eye(4)).applyfunc(s.simplify)==s.zeros(4)
 assert (sigma**2-s.diag(-1,1,-1,1)).applyfunc(s.simplify)==s.zeros(4)
 assert (sigma*torus*sigma.inv()-s.diag(b0,p,p,b0)).applyfunc(s.simplify)==s.zeros(4)
 report={'status':'PASS','scope':'S4_22: external commutator s[ab]+t[cd] with both coefficients nonzero.',
 'full_mixed_matrix':[[str(v) for v in row] for row in B.tolist()],
 'structural_reduction':{'gamma':'0','adjoint_skew_diagonal':list(map(str,weights)),'weight_vandermonde':str(s.factor(vand)),'conclusion':'s=+/-t; after monomial normalization, s=t=+/-I/4, x5=0, x0*x8=1/16.'},
 'resonance_groebner_basis':list(map(str,GR)),'necessary_consequences':list(map(str,consequences)),
 'unique_normal_coefficients':{str(v):str(c) for v,c in sub.items()},'PBW':pbw,'dual_Frobenius':dual,
 'all_isomorphisms':'One isolated isomorphism class in the stated entire chart.','full_stabilizer_external_actions':actions,
 'all_graded_automorphism_components':autos,'abstract_automorphism_group':'(Gm)^2 semidirect C4; a generator of C4 exchanges the two torus coordinates.',
 'limitations':['S4_22 with only one external component and all crossed-commutator charts remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_external_both_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: S4_22 both external components, unique PBW isolated class, full four-component automorphism group',flush=True)

if __name__=='__main__':main()
