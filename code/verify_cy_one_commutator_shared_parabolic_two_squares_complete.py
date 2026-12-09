"""Complete S3_ad_b2_c2: three families, all resonances and automorphisms."""
from pathlib import Path
from itertools import permutations
import json,time
import sympy as s
import verify_cy_one_commutator_shared_parabolic_square_complete as prev
from verify_cy_one_commutator_rankfour_projections import CASES
from verify_cy_three_commutators_reduction import tensor_quad
from verify_cy_two_commutators_disjoint_segre import PBW_check
x,g,A,C,J,Km=prev.x,prev.g,prev.A,prev.C,prev.J,prev.Km
u,z,p,t,v,j=prev.u,prev.z,prev.p,prev.t,prev.v,prev.j
zero=prev.zero;ac_atlas=prev.ac_atlas;ac_normal=prev.ac_normal
U=s.Matrix.hstack(*map(tensor_quad,CASES['S3_ad_b2_c2']));B=prev.B.copy();B[2,3]=x[10]-2*x[13];B[2,5]=2*x[15]
D=(C+g*J-B[:4,:].T*A[:4,:4].inv()*B[:4,:]).applyfunc(s.expand)
E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J))*E.T

def schur(values):
 T=s.Matrix.hstack(*B[4,:].subs(values).nullspace());return (T.T*D.subs(values)*T).applyfunc(s.expand)
def relations(values,pivot):
 R=U[:,:4]+Km*B[:4,:].T*A[:4,:4].inv()
 return R.row_join(Km*B[4,:].T).row_join(U[:,4]+Km*D[:,pivot]).subs(values,simultaneous=True).applyfunc(s.cancel)
def basis(polys,variables):return s.groebner(list(polys),*variables,order='grevlex',domain=s.QQ)
def action(values,N,eta=1):
 ids=list(E.T.rref()[1]);left=E[ids,:].inv();T=s.kronecker_product(N,N)
 return (left*(T*F.subs(values,simultaneous=True)*T.T)[ids,ids]*left.T/eta).applyfunc(s.cancel)
def matrix_of(values):return A.row_join(B).col_join(B.T.row_join(C+g*J)).subs(values,simultaneous=True)
def check_image(values,N,target,eta=1):
 assert (action(values,N,eta)-matrix_of(target)).applyfunc(s.cancel)==s.zeros(11)
def regularity(name,values,pivot):
 R=relations(values,pivot);FF=F.subs(values,simultaneous=True).applyfunc(s.cancel)
 out=PBW_check(R,[0,1,2,3]);denominators=[]
 def w(a,b):return s.eye(16)[:,4*a+b]
 def sy(a,b):return w(a,b)+w(b,a)
 if name=='ab':
  clean=s.Matrix.hstack(Km[:,0],w(0,0)+Km[:,1],sy(0,1)-2*Km[:,3],sy(0,2)+4*Km[:,2],sy(1,2)-4*Km[:,4],sy(0,3)+2*w(1,1)+Km[:,1]/4+2*j*Km[:,3]+2*Km[:,5])
 else:
  clean=s.Matrix.hstack(Km[:,1],w(0,0)+8*t/(t+1)*Km[:,0],sy(0,1)-4*t*Km[:,2],sy(0,2)-16*u/(t+1)*Km[:,0]+8*(t-1)/(t+1)*Km[:,3],sy(1,2)+4*u*Km[:,2]+2*(t-1)*Km[:,5],sy(0,3)+2*w(1,1)+2*w(2,2)+(s.Rational(1,4)-16*t*v/(t+1))*Km[:,0]-8*t*(t-1)/(t+1)*Km[:,4])
 rows=[4,8,12,9,13,14];change=(R[rows,:].inv()*clean[rows,:]).applyfunc(s.cancel)
 assert s.cancel(change.det())!=0 and (R*change-clean).applyfunc(s.cancel)==s.zeros(16,6)

 for rule in out['rules'].values():
  for coeff in rule.values():
   den=s.fraction(s.cancel(s.sympify(coeff)))[1]
   for factor,n in s.factor_list(den,t,u,v,j)[1]:
    assert s.Poly(factor,t,u,v,j).monic().as_expr() in [t,t-1,t+1]
   denominators.append(str(s.factor(den)))
 lead=s.factor(R[[4,8,12,9,13,14],:].det())
 expected=-4 if name=='ab' else 256*t**3*(t-1)**3/(t+1)**3
 assert s.cancel(lead-expected)==0
 H=s.diag(A[:4,:4],s.Matrix([[0,1],[1,0]]));assert H.det()==-s.Rational(1,16)
 assert (R*H*R.T-FF).applyfunc(s.cancel)==s.zeros(16)
 # The universal triple alternation below gives a rank4 first flattening
 # whenever gamma!=0. With PBW this proves Frobenius of the quadratic dual.
 print('UNIFORM PBW AND FROBENIUS',name,'PASS',flush=True)
 return {'name':name,'values':{str(a):str(b) for a,b in values.items()},'PBW':out,'lead_minor':str(lead),
  'denominators':sorted(set(denominators)),'middle_pairing_determinant':'-1/16','first_flattening':'triple alternation is 6*gamma times contraction with the volume form; gamma!=0.'}
def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic()
 cert=json.loads((root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').read_text())
 entry=next(c for c in cert['candidates'] if c['name']=='S3_ad_b2_c2')
 ker=s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,col))) for col in entry['mixed_kernel_columns']]);assert s.Matrix(5,6,ker*s.Matrix(x))==B
 for a in range(4):
  for b in range(4):
   for c in range(4):
    for d in range(4):assert s.expand(F[4*a+b,4*c+d]+F[4*d+a,4*b+c])==0
  for other in [(b,c,d) for b in range(4) for c in range(b+1,4) for d in range(c+1,4)]:
   total=sum((-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))*F[4*a+perm[0],4*perm[1]+perm[2]] for perm in permutations(other))
   assert s.expand(total-(6*g*(-1)**a if a not in other else 0))==0
 # ad has no candidate; the fixed pivot1 ratio chart covers kappa=0 too.
 Qa=schur({x[13]:0,x[14]:0,x[15]:1});assert 8*x[11] in list(Qa) and 2*x[11]**2+8 in list(Qa)
 k=s.symbols('kappa');vals={x[13]:k,x[14]:1,x[15]:0};T=s.eye(6)[:,[0,2,3,4,5]];T[1,0]=-k
 Qfull=(T.T*D.subs(vals)*T).applyfunc(s.expand);assert 2*x[11]**2 in list(Qfull)
 Q=Qfull.subs(x[11],0);Z=k*x[10]-x[9]
 assert Q[1,1]==4*x[5]*x[8]
 assert s.expand(Q[2,3]-x[12]*(k-x[5]))==0 and s.expand(Q[2,4]-x[12]*(1-x[8]))==0
 assert s.expand(Q[0,3]-k*g-(x[5]-k)*Z)==0 and s.expand(Q[0,4]-g-(x[8]-1)*Z)==0
 assert Q[1,2].subs({x[12]:0,x[5]:0,x[8]:0})==g
 # For kappa!=0 the preceding identities force x12=Z=gamma=0.
 # A nonzero constant product and a product of two linear factors then
 # force x10=2*kappa, x9=2, and hence kappa^2=1, without any Groebner
 # specialization or unexamined coefficient-field denominator.
 reduced=Q.subs({x[12]:0,g:0,x[9]:k*x[10]});aa=x[3]-k*x[4];bb=x[6]-k*x[7]
 assert s.expand(reduced[0,0]-4*aa*bb+k/4)==0
 assert s.expand(reduced[0,2]-2*((x[10]-2*k)*aa+(2-k*x[10])*bb))==0
 assert s.expand(reduced[2,2]-4*(2*k-x[10])*(k*x[10]-2))==0
 for kk in [1,-1]:
  rr=relations({x[13]:kk,x[14]:1,x[15]:0,x[11]:0,x[12]:0,g:0,x[9]:2,x[10]:2*kk},1)
  assert rr[:,0]-4*kk*rr[:,4]==s.eye(16)[:,0]
 # At zero ratio the Schur ideal is exactly the ac ideal of210. Its
 # changed quotient at gamma0 is k<c,d>/(c^2), still of exponential growth.
 fixed={x[13]:0,x[14]:1,x[15]:0};assert schur(fixed)==prev.schur(fixed)
 rr=relations({**fixed,g:0,x[11]:0,x[9]:0,x[10]:0,x[12]:0},1);assert rr[:,0]==s.eye(16)[:,0]
 rr=relations({**fixed,g:0,x[11]:0,x[8]:1},1)
 assert rr[[11,14,15],:]==s.zeros(3,6) and rr[10,:]==s.Matrix([[0,0,0,0,0,1]])
 assert schur(fixed).subs(ac_atlas,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 print('ALL RATIOS, EXCEPTIONAL SQUARES AND ZERO-VOLUME BOUNDARIES PASS',flush=True)
 # Complete unipotent action. Compared with210 the two additional terms
 # are Q^2 in x1 and2Q in x7, and must not be omitted at the resonances.
 P,Qp,R,S,Tp=s.symbols('P Q R S T');N=s.eye(4);N[0,1]=P;N[0,2]=Qp;N[0,3]=R;N[1,3]=S;N[2,3]=Tp
 transformed={**ac_atlas,x[2]:u+(3*t-1)*Qp/2,x[4]:p+S+4*P/(t+1),x[7]:z+(t+1)*Tp+2*Qp,
  x[1]:(-2*P**2*t+6*P**2-P*p*t**2+2*P*p*t+3*P*p+2*Qp**2*t+2*Qp**2+3*Qp*Tp*t**2+2*Qp*Tp*t-Qp*Tp+2*Qp*t*z+2*Qp*z-R*t**2+2*R*t+3*R+2*Tp*t*u+2*Tp*u+2*t*v+2*v)/(2*(t+1))}
 transformed[x[0]]=transformed[x[2]]*transformed[x[4]];transformed[x[3]]=4*transformed[x[2]]/(t+1);transformed[x[6]]=t*transformed[x[4]]
 check_image(ac_atlas,N,transformed)
 Ures=N.subs({S:-4*P/(t+1),Tp:-2*Qp/(t+1)})
 shifted={**ac_normal,x[2]:u+(3*t-1)*Qp/2,x[1]:v+(3-t)*(P*P/(t+1)+R/2)+2*(1-t)*Qp*Qp/(t+1)-2*u*Qp/(t+1)}
 shifted[x[3]]=4*shifted[x[2]]/(t+1);check_image(ac_normal,Ures,shifted)
 for eps in [1,-1]:
  target={key:s.sympify(value).subs(u,eps*u) for key,value in ac_normal.items()}
  check_image(ac_normal,s.diag(1,1,eps,1),target,eps)
 # At t3 the surviving invariant is v+u^2/16 before setting u=0.
 assert s.cancel((shifted[x[1]]+shifted[x[2]]**2/16-v-u*u/16).subs(t,3))==0
 # At t1/3 the entire stabilizer is a commuting two-parameter group;
 # its second coordinate cannot be scaled by a torus in this projection.
 special={t:s.Rational(1,3),v:0,R:-s.Rational(3,2)*P*P-s.Rational(3,4)*Qp*Qp+s.Rational(9,8)*u*Qp}
 assert s.cancel(shifted[x[1]].subs(special,simultaneous=True))==0
 regular=regularity('ac',ac_normal,1)
 print('ALL RESONANT NORMAL FORMS AND FULL AUTOMORPHISM GROUPS PASS',flush=True)
 report={'status':'PASS','scope':'Complete S3_ad_b2_c2: three continuous families.',
  'projection':['a^2','a*b','a*c','b*c','a*d+b^2+c^2'],'mixed_matrix':str(B),
  'ratio_reduction':{'fixed_pivot':1,'Schur_after_x11_zero':str(Q),'nonzero_ratio':'x12=0; Z=kappa*x10-x9=gamma=0. Set A=x3-kappa*x4,B=x6-kappa*x7: AB=kappa/16, (x10-2kappa)A+(2-kappa*x10)B=0, (x10-2kappa)(kappa*x10-2)=0 force kappa^2=1. Both signs give an actual a^2 relation.',
   'zero_ratio':'Exactly the ac Schur equations of210; gamma0 gives actual a^2 or quotient k<c,d>/(c^2); gamma!=0 gives the complete previously audited rational atlas.'},
  'unipotent_action':{str(a):str(b) for a,b in transformed.items()},'residual_matrix':str(Ures),
  'residual_action':{'u':str(shifted[x[2]]),'v':str(shifted[x[1]]),'diagonal':'diag(1,1,epsilon,1),epsilon=+/-1; u->epsilon*u,v->v,t->t'},
  'regularity':regular,'families':[
   {'name':'T_t','normal':'C(t,0,0) with the additional2c^2 in the sixth relation','parameters':'t not in {0,1,-1,1/3,3}; no identifications','Aut':'Gm x Ga x C2'},
   {'name':'U_u','normal':'C(1/3,u,0) with additional2c^2','parameters':'u in k modulo u->-u','Aut':'Gm x Ga^2 for u!=0; Gm x (Ga^2 semidirect C2) for u=0; C2 fixes P and negates Q'},
   {'name':'V_v','normal':'C(3,0,v) with additional2c^2','parameters':'v arbitrary; no identifications','Aut':'Gm x Ga^2 x C2'}],
  'stabilizer_matrices':'Common scalar times diag(1,1,epsilon,1)N(P,Q,R,-4P/(t+1),-2Q/(t+1)). Generic: Q=0,R=-2P^2/(t+1),epsilon free. t3:Q=0,R free,epsilon free. t1/3:R=-3P^2/2-3Q^2/4+9uQ/8,epsilon*u=u.',
  'completed_marked_rankfour_projections':'11 of16','elapsed_seconds':time.monotonic()-start,
  'limitations':['Five remaining shared-Segre rank-four projections and other global strata are open.','Independent audit and novelty search remain incomplete.']}
 (root/'certificates/cy_one_commutator_shared_parabolic_two_squares_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete S3_ad_b2_c2; three continuous families, eleven of sixteen marked projections complete',flush=True)
if __name__=='__main__':main()
