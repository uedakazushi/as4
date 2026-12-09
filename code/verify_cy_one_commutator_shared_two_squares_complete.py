"""Complete S3_b2_c2, including every continuous commutator parameter.

The exceptional nondecomposable supports are treated by actual saturation,
not by extending a generic coefficient-field computation across k=+/-1.
"""
from pathlib import Path
from itertools import permutations
import json,time
import sympy as s
import verify_cy_one_commutator_shared_one_square_complete as seed
from verify_cy_one_commutator_rankfour_projections import CASES
from verify_cy_three_commutators_reduction import tensor_quad
from verify_cy_two_commutators_disjoint_segre import PBW_check
from exact_multivariate_hilbert import FractionField,hilbert
from exact_precancelled_fractions import enable
x,g,A,C,J,Km=seed.x,seed.g,seed.A,seed.C,seed.J,seed.Km
U=s.Matrix.hstack(*map(tensor_quad,CASES['S3_b2_c2']));B=seed.B.copy();B[2,3]=x[10]-2*x[13];B[2,5]=2*x[15];B[3,5]=2*x[17]
D=(C+g*J-B[:4,:].T*A[:4,:4].inv()*B[:4,:]).applyfunc(s.expand)
E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J))*E.T
zero=seed.zero;k,Y,u,v,p,h,m,L,H,M=s.symbols('k Y u v p h m L H M')
atlas={**zero,x[0]:u,x[1]:h*v/4,x[2]:-g*v/16,x[3]:p,x[4]:h,x[5]:-g/4,x[7]:v,x[10]:4,x[13]:1}
normal={**zero,g:1,x[5]:-s.Rational(1,4),x[10]:4,x[13]:1}
ORBIT={'bc':(0,0,0,1,0,0),'ab_kac':(1,k,0,0,0,0),'ad':(0,0,1,0,0,0),
 'ad_bc':(0,0,1,1,0,0),'bd_kcd':(0,0,0,0,1,k),'bd_kcd_ac':(0,1,0,0,1,k)}
def fixed(name):return dict(zip(x[13:],ORBIT[name]))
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
def check_image(values,N,target,eta=1):assert (action(values,N,eta)-matrix_of(target)).applyfunc(s.cancel)==s.zeros(11)
def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();enable();audits=[]
 cert=json.loads((root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').read_text())
 entry=next(c for c in cert['candidates'] if c['name']=='S3_b2_c2')
 ker=s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,col))) for col in entry['mixed_kernel_columns']]);assert s.Matrix(5,6,ker*s.Matrix(x))==B
 for a in range(4):
  for b in range(4):
   for c in range(4):
    for d in range(4):assert s.expand(F[4*a+b,4*c+d]+F[4*d+a,4*b+c])==0
  for other in [(b,c,d) for b in range(4) for c in range(b+1,4) for d in range(c+1,4)]:
   total=sum((-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))*F[4*a+perm[0],4*perm[1]+perm[2]] for perm in permutations(other))
   assert s.expand(total-(6*g*(-1)**a if a not in other else 0))==0
 vs=[g,*x[:13]];allvs=[Y,*vs,k]
 for name in ['ad','ad_bc']:
  GB=basis(schur(fixed(name)),vs);assert list(GB)==[1];audits.append({'branch':name,'basis':['1']})
 # bc has the same Schur equations as215, but its quotient now has c^2.
 Q=schur(fixed('bc'));assert Q==seed.schur(seed.fixed('bc'));assert 2*x[11]**2 in list(Q)
 GB=basis(Q.subs(x[11],0),vs);assert GB.reduce(g*g)[1]==0 and GB.reduce(x[8]**3)[1]==0
 for name,pivot in [('bc',3),('ab_kac',0)]:
  RR=relations({**fixed(name),g:0,x[8]:0,x[11]:0},pivot)
  assert RR[[11,14,15],:]==s.zeros(3,6) and RR[10,:]==s.Matrix([[0,0,0,0,0,1]])
 audits.append({'branch':'bc','basis_after_x11_zero':list(map(str,GB)),'conclusion':'quotient k<c,d>/(c^2), exponential growth'})
 # Internal continuous parameter: split x5*x8=0 only after x11=0.
 vals=fixed('ab_kac');Q=schur(vals);assert 2*x[11]**2 in list(Q) and -4*x[11]*x[2]+4*x[5]*x[8] in list(Q)
 for j,targets in [(x[5],[x[8],x[12],x[10]-2,k*x[9]-2]),(x[8],[x[5],x[12],x[9]-2*k,x[10]-2*k*k])]:
  GB=basis(list(Q.subs({g:0,x[11]:0}))+[Y*j-1],allvs);assert all(GB.reduce(a)[1]==0 for a in targets)
  RR=relations({**vals,g:0,x[11]:0,x[12]:0},0)
  vector=RR[:,0]-(2*x[9] if j==x[5] else 4*k)*RR[:,4]-U[:,0]
  assert all(GB.reduce(s.expand(a))[1]==0 for a in vector)
  audits.append({'branch':'ab_kac_gamma0_'+str(j)+'_nonzero','saturated_basis':list(map(str,GB)),'conclusion':'actual a^2'})
 # gamma!=0 forces x5!=0, x8=0, then k=0 directly from three entries.
 assert -g-x[10]*x[5]+k*x[5]*x[9] in list(Q.subs(x[11],0))
 assert -g*k in list(Q.subs({x[11]:0,x[8]:0}))
 Qab=Q.subs(k,0);Gn=basis(list(Qab.subs(x[11],0))+[Y*g-1],[Y,*vs])
 targets=[g+4*x[5],x[6],x[8],x[9],x[10]-4,x[12],4*x[1]-x[4]*x[7],16*x[2]+g*x[7]]
 assert all(Gn.reduce(a)[1]==0 for a in targets) and Qab.subs(atlas,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 audits.append({'branch':'ab_kac_nonzero_volume','saturated_basis_at_k0':list(map(str,Gn)),
  'coverage':'x11=0, x5*x8=0; gamma!=0 forces x5!=0, x8=0 and k=0.','atlas':{str(a):str(b) for a,b in atlas.items()}})
 # The shear works before Schur on both external support families.
 q=s.symbols('q');N=s.eye(4);N[0,1]=k*q;N[0,2]=-q
 targets=[g,x[0],x[1],x[2],x[5],x[8],x[10],x[11],x[4]-x[6],x[3]*x[6],x[6]*x[7],x[3]*x[7]+x[6]**2+s.Rational(1,16)]
 for name,nondec in [('bd_kcd',0),('bd_kcd_ac',1)]:
  vals=fixed(name);Q=schur(vals);image=action(vals,N)
  assert s.expand(image[3,7]-x[11]-2*q*(k*k-1))==0 and image[4,5:]==B[4,:].subs(vals)
  # Separate gamma0 only in the decomposable family; the other forces it.
  extra=[x[11],Y*(k*k-1)-1]+([g] if not nondec else [])
  GB=basis(list(Q)+extra,allvs);tt=targets+[x[9]-2*nondec]
  assert all(GB.reduce(a)[1]==0 for a in tt)
  values={**zero,g:0,x[3]:L,x[4]:H,x[6]:H,x[7]:M,x[12]:m,x[9]:2*nondec,**vals}
  RR=relations(values,4);Ghv=basis([L*H,M*H,L*M+H*H+s.Rational(1,16)],[L,H,M])
  a,b,c,d=s.eye(4).columnspace();square=s.kronecker_product(b+c,b+c)
  assert all(Ghv.reduce(s.expand(a))[1]==0 for a in RR[:,5]+2*RR[:,3]-square)
  audits.append({'branch':name+'_generic','normalized_saturated_basis':list(map(str,GB)),
   'domain':'k^2!=1; gamma0 only for bd_kcd','conclusion':'actual (b+c)^2'})
  # k=-1 is the image of k=1 under diag(1,1,-1,-1).
  flip=s.diag(1,1,-1,-1);beta=s.kronecker_product(flip,flip)*Km*B[4,:].subs(vals).T/(-1)
  assert (beta-Km*B[4,:].subs(vals).subs(k,-k).T).applyfunc(s.expand)==s.zeros(16,1)
  Qone=Q.subs(k,1)
  if nondec:
   Gsat=basis(list(Qone)+[Y*x[11]-1],[Y,*vs]);assert list(Gsat)==[1]
   GB=basis(list(Qone)+[x[11]],vs);tt=[g,x[5]-x[8],x[8]**2]
   assert all(GB.reduce(a)[1]==0 for a in tt)
  else:
   assert -4*x[11]**2 in list(Qone)
   GB=basis(Qone.subs(x[11],0),vs);tt=[g*g,x[5]**2,x[8]**2];assert all(GB.reduce(a)[1]==0 for a in tt)
  for ep in [1,-1]:
   f={a:s.sympify(b).subs(k,ep) for a,b in vals.items()};RR=relations({**f,g:0,x[11]:0,x[5]:0,x[8]:0},4)
   square=s.kronecker_product(b+ep*c,b+ep*c)
   assert (RR[:,5]+2*ep*RR[:,3]-square).applyfunc(s.expand)==s.zeros(16,1)
  audits.append({'branch':name+'_exceptional','basis_after_x11_zero':list(map(str,GB)),
   'x11_nonzero_saturation':['1'] if nondec else 'Schur entry -4*x11^2',
   'domain':'k=+1 and k=-1','conclusion':'actual (b+k*c)^2'})
 # Only one generic external nonzero-volume chart remains, at k0.
 Q=schur(fixed('bd_kcd'));Gn=basis(list(Q)+[x[11],Y*g*(k*k-1)-1],allvs)
 tt=[k,x[1],x[2],x[4],x[6],x[7],x[8],x[9],x[11],4*x[0]-g,x[5]+2*g*g,4*g*x[10]-1,x[3]-g*g*x[12]]
 assert all(Gn.reduce(a)[1]==0 for a in tt)
 values={**zero,x[0]:g/4,x[3]:g*g*m,x[5]:-2*g*g,x[10]:1/(4*g),x[12]:m,x[17]:1}
 assert Q.subs(k,0).subs(values,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 RR=relations(values,4);K=FractionField([g,m]);rels=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)]
 dims,steps=hilbert(rels,K,3);assert dims==[1,4,10,21]
 audits.append({'branch':'bd_nonzero_volume','saturated_basis':list(map(str,Gn)),
  'atlas':{str(a):str(b) for a,b in values.items()},'dimensions':dims,'steps':steps,
  'uniformity':'All larger minors of the original degree3 relation matrix vanish identically, hence A3>=21 for every gamma!=0 and m.'})
 print('ALL CONTINUOUS SUPPORTS, SPECIAL k VALUES AND ZERO BOUNDARIES PASS',flush=True)
 # Full residual group in the sole regular ab chart.
 P,Q,R,S,T=s.symbols('P Q R S T');N=s.eye(4);N[0,1]=P;N[0,2]=Q;N[0,3]=R;N[1,3]=S;N[2,3]=T
 up=(16*P*P-6*P*S*g+16*P*p-16*Q*Q-8*Q*h+2*R*g-S*g*v+16*u)/16
 pp=p+2*P-S*g/4;hp=h+4*Q-T*g/4;vp=v+6*P
 target={**atlas,x[0]:up,x[1]:hp*vp/4,x[2]:-g*vp/16,x[3]:pp,x[4]:hp,x[7]:vp};check_image(atlas,N,target)
 rho,delta=s.symbols('rho delta',nonzero=True)
 for eps in [1,-1]:
  diag=s.diag(rho,eps*rho,rho,delta)
  target={key:s.cancel(s.sympify(value).subs({g:delta*g/rho,p:eps*p,v:eps*v},simultaneous=True)) for key,value in atlas.items()};target[g]=delta*g/rho
  check_image(atlas,diag,target,eps*rho**4)
 RR=relations(normal,0);FF=F.subs(normal);pbw=PBW_check(RR,[0,1,2,3]);assert RR[[4,8,12,9,13,14],:].det()==-4
 pairing=s.diag(A[:4,:4],s.Matrix([[0,1],[1,0]]));assert pairing.det()==-s.Rational(1,16)
 assert (RR*pairing*RR.T-FF).applyfunc(s.cancel)==s.zeros(16)
 Aut=N.subs({P:0,R:8*Q*Q,S:0,T:16*Q});check_image(normal,Aut,normal)
 check_image(normal,s.diag(1,-1,1,1),normal,-1)
 report={'status':'PASS','scope':'Complete S3_b2_c2: exactly one AS-regular isomorphism class, including every continuous support parameter and its special values.',
  'mixed_matrix':str(B),'complete_support_families':{a:list(map(str,b)) for a,b in ORBIT.items()},'candidate_audits':audits,
  'regular_normal_form':{str(a):str(b) for a,b in normal.items()},'PBW':pbw,'automorphisms':'common scalar times diag(1,eps,1,1)*[[1,0,Q,8Q^2],[0,1,0,0],[0,0,1,16Q],[0,0,0,1]], eps=+/-1; Gm x Ga x C2.',
  'Frobenius':'Alt234(F)=6*gamma*volume at gamma1; middle pairing determinant -1/16; PBW dual Hilbert14641.',
  'completed_marked_rankfour_projections':'16 of16','elapsed_seconds':time.monotonic()-start,
  'limitations':['This completes the one-commutator CY stratum with symmetric rank4 only. Symmetric rank5, other global strata, independent audit and novelty search remain open.']}
 (root/'certificates/cy_one_commutator_shared_two_squares_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete S3_b2_c2; all sixteen marked symmetric rank4 projections complete',flush=True)
if __name__=='__main__':main()
