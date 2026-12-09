"""Complete S3_ad_b2: three continuous families and one exceptional class.

All candidate charts, global PBW rules, full residual transformations and every
resonant parameter are checked with exact rational arithmetic.
"""
from pathlib import Path
from itertools import permutations
import json,time
import sympy as s
import verify_cy_one_commutator_shared_square_exclusion as seed
from verify_cy_one_commutator_rankfour_projections import CASES
from verify_cy_three_commutators_reduction import tensor_quad
from verify_cy_two_commutators_disjoint_segre import PBW_check
from exact_multivariate_hilbert import FractionField,hilbert
from exact_precancelled_fractions import enable

x,g,A,C,J,Km=seed.x,seed.g,seed.A,seed.C,seed.J,seed.Km
U=s.Matrix.hstack(*map(tensor_quad,CASES['S3_ad_b2']))
B=s.Matrix([[x[0],x[1],x[2],(x[4]-x[6])/2,(x[5]-x[13])/2,(x[8]-x[14])/2],
 [x[3],x[4],x[5],2*x[14]-x[9],2*x[15],x[11]],
 [x[6],x[7],x[8],x[10],x[11],0],[x[9],x[10],x[11],x[12],0,0],[x[13],x[14],x[15],0,0,0]])
D=(C+g*J-B[:4,:].T*A[:4,:4].inv()*B[:4,:]).applyfunc(s.expand)
E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J))*E.T
u,z,p,t,v,j=s.symbols('u z p t v j')
zero=dict.fromkeys(x,s.Integer(0))
ab_atlas={**zero,x[0]:u,x[1]:p*t,x[2]:p,x[3]:v,x[4]:-t,x[5]:-1,x[6]:t,x[7]:-g*p/2,x[10]:g/2,x[13]:1}
ac_atlas={**zero,g:4*t*(t-1)/(t+1),x[0]:u*p,x[1]:v,x[2]:u,x[3]:4*u/(t+1),x[4]:p,x[6]:p*t,x[7]:z,x[8]:t,x[9]:4*t/(t+1),x[14]:1}
ab_normal={**zero,g:1,x[3]:j,x[5]:-1,x[10]:s.Rational(1,2),x[13]:1}
ac_normal={**zero,g:4*t*(t-1)/(t+1),x[1]:v,x[2]:u,x[3]:4*u/(t+1),x[8]:t,x[9]:4*t/(t+1),x[14]:1}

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
  clean=s.Matrix.hstack(Km[:,1],w(0,0)+8*t/(t+1)*Km[:,0],sy(0,1)-4*t*Km[:,2],sy(0,2)-16*u/(t+1)*Km[:,0]+8*(t-1)/(t+1)*Km[:,3],sy(1,2)+4*u*Km[:,2]+2*(t-1)*Km[:,5],sy(0,3)+2*w(1,1)+(s.Rational(1,4)-16*t*v/(t+1))*Km[:,0]-8*t*(t-1)/(t+1)*Km[:,4])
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
 root=Path(__file__).resolve().parents[1];start=time.monotonic();enable();audits=[]
 cert=json.loads((root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').read_text())
 entry=next(c for c in cert['candidates'] if c['name']=='S3_ad_b2')
 ker=s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,col))) for col in entry['mixed_kernel_columns']]);assert s.Matrix(5,6,ker*s.Matrix(x))==B
 for a in range(4):
  for b in range(4):
   for c in range(4):
    for d in range(4):assert s.expand(F[4*a+b,4*c+d]+F[4*d+a,4*b+c])==0
  for other in [(b,c,d) for b in range(4) for c in range(b+1,4) for d in range(c+1,4)]:
   total=sum((-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))*F[4*a+perm[0],4*perm[1]+perm[2]] for perm in permutations(other))
   expected=6*g*(-1)**a if a not in other else 0
   assert s.expand(total-expected)==0
 # The ad chart is exhausted by the same nilpotent reduction as208, but
 # its actual relation matrix is different and has degree3 dimension22.
 Q=schur({x[13]:0,x[14]:0,x[15]:1});GB=basis(Q,[g,*x[:13]])
 assert all(GB.reduce(f)[1]==0 for f in [g*g,x[7]**2,x[8]**2,x[10]**2,x[12]**2,x[11],x[4]+x[6],4*x[0]-x[3]*x[5],x[5]*x[9]-4*x[6]])
 ad={**zero,g:0,x[0]:u*p,x[1]:1/(16*z)-u*u*z,x[2]:t,x[3]:p,x[4]:-u*z,x[5]:4*u,x[6]:u*z,x[9]:z,x[15]:1}
 assert Q.subs(ad,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 R=relations(ad,2);K=FractionField([u,z,p,t]);rels=[[(i//4,i%4,K.from_sympy(R[i,j])) for i in range(16) if R[i,j]] for j in range(6)]
 dims,steps=hilbert(rels,K,3);assert dims==[1,4,10,22]
 audits.append({'branch':'ad','basis':list(map(str,GB)),'atlas':{str(a):str(b) for a,b in ad.items()},'dimensions':dims,'steps':steps,'domain':'z!=0; u,p,t arbitrary; original degree3 relation-matrix rank gives the same lower bound at every specialization.'})
 Q=schur({x[13]:1,x[14]:1,x[15]:0});GB=basis(Q,[g,*x[:13]]);assert list(GB)==[1]
 audits.append({'branch':'ab+ac','basis':['1'],'conclusion':'No candidate.'})
 Y=s.symbols('Y');variables=[g,*[a for a in x[:13] if a!=x[11]]]
 for name,last,pivot in [('ab',(1,0,0),0),('ac',(0,1,0),1)]:
  fixed=dict(zip(x[13:],last));Q=schur(fixed);assert 2*x[11]**2 in list(Q);Q=Q.subs(x[11],0)
  Gzero=basis(list(Q)+[g],variables);Gn=basis(list(Q)+[Y*g-1],[Y,*variables])
  if name=='ab':
   assert all(Gzero.reduce(f)[1]==0 for f in [x[10]**2-x[12]*x[7],x[12]*x[8]])
   rr=relations({**fixed,g:0,x[11]:0,x[10]:0,x[12]:0},pivot)
   assert rr[:,0]-2*x[9]*rr[:,4]==s.eye(16)[:,0]
   FF=F.subs({**fixed,g:0,x[11]:0,x[8]:0});assert FF[[10,11,14,15],:]==s.zeros(4,16)
   targets=[x[1]-x[2]*x[6],x[7]+g*x[2]/2,g-2*x[10],x[4]+x[6],x[5]+1,x[8],x[9],x[12]]
   atlas=ab_atlas
  else:
   assert all(Gzero.reduce(f)[1]==0 for f in [x[8]*(x[8]-1),*[x[a]*(x[8]-1) for a in [6,9,10,12]]])
   rr=relations({**fixed,g:0,x[11]:0,x[9]:0,x[10]:0,x[12]:0},pivot);assert rr[:,0]==s.eye(16)[:,0]
   FF=F.subs({**fixed,g:0,x[11]:0,x[8]:1});assert FF[[10,11,14,15],:]==s.zeros(4,16)
   targets=[x[5],x[10],x[12],x[0]-x[2]*x[4],x[6]-x[4]*x[8],(x[8]+1)*x[3]-4*x[2],(x[8]+1)*x[9]-4*x[8],g-4*x[8]+2*x[9]]
   atlas=ac_atlas
  assert all(Gn.reduce(f)[1]==0 for f in targets)
  assert Q.subs(atlas,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
  audits.append({'branch':name,'zero_volume_basis':list(map(str,Gzero)),'nonzero_volume_saturated_basis':list(map(str,Gn)),
   'nonzero_volume_atlas':{str(a):str(b) for a,b in atlas.items()},'zero_volume_obstruction':'Actual a^2 relation or quotient onto the free algebra on c,d.'})
 print('ALL CANDIDATE ORBITS AND ZERO-VOLUME BOUNDARIES PASS',flush=True)
 # Full five-parameter unipotent action, checked before normalizing.
 P,Q,R,S,T=s.symbols('P Q R S T');N=s.eye(4);N[0,1]=P;N[0,2]=Q;N[0,3]=R;N[1,3]=S;N[2,3]=T
 ab_new={**ab_atlas,x[0]:(2*P*P-4*P*S+2*P*v-Q*Q*g+4*Q*t+4*R+2*S*p+2*u)/2,
  x[2]:p-2*P,x[3]:v+2*P,x[6]:t+T-Q*g/2}
 ab_new[x[1]]=ab_new[x[2]]*ab_new[x[6]];ab_new[x[4]]=-ab_new[x[6]];ab_new[x[7]]=-g*ab_new[x[2]]/2
 check_image(ab_atlas,N,ab_new)
 ac_new={**ac_atlas,x[2]:u+(3*t-1)*Q/2,x[4]:p+S+4*P/(t+1),x[7]:z+(t+1)*T,
  x[1]:(-2*P**2*t+6*P**2-P*p*t**2+2*P*p*t+3*P*p+3*Q*T*t**2+2*Q*T*t-Q*T+2*Q*t*z+2*Q*z-R*t**2+2*R*t+3*R+2*T*t*u+2*T*u+2*t*v+2*v)/(2*(t+1))}
 ac_new[x[0]]=ac_new[x[2]]*ac_new[x[4]];ac_new[x[3]]=4*ac_new[x[2]]/(t+1);ac_new[x[6]]=t*ac_new[x[4]]
 check_image(ac_atlas,N,ac_new)
 # After p=z=0 in the ac chart the remaining shifts are independent.
 reduced={S:-4*P/(t+1),T:0,p:0,z:0}
 assert s.cancel(ac_new[x[1]].subs(reduced,simultaneous=True)-v-(3-t)*(P*P/(t+1)+R/2))==0
 # Diagonal actions show why ab has j modulo sign while t and v at t3
 # are absolute invariants, and why u at t1/3 has two orbits.
 rho,lam=s.symbols('rho lam',nonzero=True)
 diag_ab=s.diag(rho,1,1/rho,1/rho);eta= rho
 ab_target={k:s.cancel(s.sympify(val).subs({g:g/rho**2,u:rho**2*u,p:rho*p,t:t,v:rho*v},simultaneous=True)) for k,val in ab_atlas.items()}
 ab_target[g]=g/rho**2
 check_image(ab_atlas,diag_ab,ab_target,eta)
 diag_ac=s.diag(1,1,lam,1)
 ac_target={k:s.cancel(s.sympify(val).subs({u:u/lam,z:lam*z},simultaneous=True)) for k,val in ac_atlas.items()}
 check_image(ac_atlas,diag_ac,ac_target,lam)
 regular=[regularity('ab',ab_normal,0),regularity('ac',ac_normal,1)]
 # Complete stabilizer matrices of the final normal forms.
 Ua=N.subs({P:0,R:Q*Q/4,T:Q/2});check_image(ab_normal,Ua,ab_normal)
 for eps in [1,-1]:check_image(ab_normal,s.diag(eps,1,eps,eps),{**ab_normal,x[3]:eps*j},eps)
 Uc=N.subs({S:-4*P/(t+1),T:0});image=action(ac_normal,Uc)
 shifted={**ac_normal,x[2]:u+(3*t-1)*Q/2,x[1]:v+(3-t)*(P*P/(t+1)+R/2)};shifted[x[3]]=4*shifted[x[2]]/(t+1)
 assert (image-matrix_of(shifted)).applyfunc(s.cancel)==s.zeros(11)
 print('ALL NORMAL-FORM ACTIONS, RESONANCES AND STABILIZERS PASS',flush=True)
 report={'status':'PASS','scope':'Complete S3_ad_b2: three continuous families and one exceptional class.',
  'projection':['a^2','a*b','a*c','b*c','a*d+b^2'],'mixed_matrix':str(B),'candidate_audits':audits,
  'regularity':regular,'unipotent_matrix':str(N),'ab_unipotent_action':{str(k):str(val) for k,val in ab_new.items()},
  'ac_unipotent_action':{str(k):str(val) for k,val in ac_new.items()},
  'families':[{'name':'A_j','normal':'ab','parameters':'j in k modulo j->-j','Aut':'Gm x Ga^2 if j!=0; Gm x (Ga^2 semidirect C2) if j=0; C2 fixes Q and negates S.'},
   {'name':'T_t','normal':'ac,u=v=0','parameters':'t not in {0,1,-1,3}; no identifications','Aut':'Gm^2 x Ga except t=1/3; there Gm x (Ga^2 semidirect Gm), second torus fixes P and scales Q inversely.'},
   {'name':'V_v','normal':'ac,t=3,u=0','parameters':'v arbitrary; no identifications','Aut':'Gm^2 x Ga^2'}],
  'exceptional_class':{'name':'I','normal':'ac,t=1/3,u=1,v=0','Aut':'Gm x Ga^2'},
  'ac_stabilizer':'common scalar times diag(1,1,lambda,1) times N(P,Q,R,S=-4P/(t+1),T=0); require (3t-1)Q=0, (3-t)(R/2+P^2/(t+1))=0, and lambda=1 if u=1.',
  'ab_stabilizer':'common scalar times diag(epsilon,1,epsilon,epsilon) times N(P=0,Q,R=Q^2/4,S,T=Q/2); epsilon=+/-1 and epsilon*j=j.',
  'completed_marked_rankfour_projections':'10 of16','elapsed_seconds':time.monotonic()-start,
  'limitations':['Six remaining shared-Segre rank-four projections and other global strata are open.','Independent audit and novelty search remain incomplete.']}
 (root/'certificates/cy_one_commutator_shared_parabolic_square_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete S3_ad_b2; three continuous families and one exceptional class, ten of sixteen marked projections complete',flush=True)
if __name__=='__main__':main()
