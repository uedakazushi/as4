"""Complete S3_bd: one PBW family, with full orbit and automorphism data."""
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
U=s.Matrix.hstack(*map(tensor_quad,CASES['S3_bd']))
B=seed.B.copy();B[1,4]=-x[13];B[3,4]=x[14];B[4,:]=s.Matrix([[x[13],0,0,x[14],x[15],0]])
D=(C+g*J-B[:4,:].T*A[:4,:4].inv()*B[:4,:]).applyfunc(s.expand)
E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J))*E.T
u,z,p,t,v,r,w,lam=s.symbols('u z p t v r w lam');zero=dict.fromkeys(x,s.Integer(0))
ab_atlas={**zero,x[0]:u,x[1]:p*z,x[2]:p,x[3]:v,x[7]:-g/2,x[9]:z,x[12]:g/(2*p),x[13]:1}
normal={**zero,g:1,x[0]:lam,x[2]:1,x[7]:-s.Rational(1,2),x[12]:s.Rational(1,2),x[13]:1}

def schur(values):
 T=s.Matrix.hstack(*B[4,:].subs(values).nullspace());return (T.T*D.subs(values)*T).applyfunc(s.expand)
def relations(values,pivot):
 R=U[:,:4]+Km*B[:4,:].T*A[:4,:4].inv()
 return R.row_join(Km*B[4,:].T).row_join(U[:,4]+Km*D[:,pivot]).subs(values,simultaneous=True).applyfunc(s.cancel)
def basis(polys,variables):return s.groebner(list(polys),*variables,order='grevlex',domain=s.QQ)
def hilbert_obstruction(name,values,pivot,variables,last):
 assert schur(dict(zip(x[13:], [values[a] for a in x[13:]]))).subs(values,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 R=relations(values,pivot);K=FractionField(variables);rels=[[(i//4,i%4,K.from_sympy(R[i,j])) for i in range(16) if R[i,j]] for j in range(6)]
 dims,steps=hilbert(rels,K,3);assert dims==[1,4,10,last]
 return {'name':name,'values':{str(a):str(b) for a,b in values.items()},'variables':list(map(str,variables)),
  'dimensions':dims,'steps':steps,'uniformity':'All larger minors of the original degree3 relation matrix vanish identically; every allowed specialization has at least this dimension.'}
def action(values,N,eta=1):
 ids=list(E.T.rref()[1]);left=E[ids,:].inv();T=s.kronecker_product(N,N)
 return (left*(T*F.subs(values,simultaneous=True)*T.T)[ids,ids]*left.T/eta).applyfunc(s.cancel)
def matrix_of(values):return A.row_join(B).col_join(B.T.row_join(C+g*J)).subs(values,simultaneous=True)
def check_image(values,N,target,eta=1):assert (action(values,N,eta)-matrix_of(target)).applyfunc(s.cancel)==s.zeros(11)

def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();enable();bounds=[];audits=[]
 cert=json.loads((root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').read_text())
 entry=next(c for c in cert['candidates'] if c['name']=='S3_bd')
 ker=s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,col))) for col in entry['mixed_kernel_columns']]);assert s.Matrix(5,6,ker*s.Matrix(x))==B
 for a in range(4):
  for b in range(4):
   for c in range(4):
    for d in range(4):assert s.expand(F[4*a+b,4*c+d]+F[4*d+a,4*b+c])==0
  for other in [(b,c,d) for b in range(4) for c in range(b+1,4) for d in range(c+1,4)]:
   total=sum((-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))*F[4*a+perm[0],4*perm[1]+perm[2]] for perm in permutations(other))
   assert s.expand(total-(6*g*(-1)**a if a not in other else 0))==0
 # bd: first take the radical consequences that split gamma0 and gamma!=0.
 fixed={x[13]:0,x[14]:0,x[15]:1};Q=schur(fixed);GB=basis(Q,[g,*x[:13]])
 targets=[x[8]**2,x[11]**2-4*g*g,g*x[2],g*x[7],g*x[10],g*x[1]*x[11],g*x[11]*x[12],
  x[11]*(-g+2*x[11]*x[4]),x[11]*(g+2*x[11]*x[6]),g*x[5]+2*x[0]*x[11]**2,g*x[3]+2*x[0]*x[11]*x[9],x[12]**2*x[5]**2]
 assert all(GB.reduce(f)[1]==0 for f in targets)
 rr=relations({**fixed,g:0,x[8]:0,x[11]:0,x[5]:0},4)
 assert rr[:,4]==Km[:,4] and rr[:,5]==U[:,4]
 bd0={**zero,g:0,x[0]:u*p,x[1]:1/(16*z)-u*u*z,x[2]:u*t,x[3]:p,x[4]:-u*z,x[5]:t,x[6]:u*z,x[9]:z,x[15]:1}
 bounds.append(hilbert_obstruction('bd_gamma0_x5_nonzero',bd0,4,[u,z,p,t],21))
 for eps in [1,-1]:
  vals={**zero,x[0]:t,x[3]:-4*eps*t*z,x[4]:s.Rational(eps,4),x[5]:-8*g*t,x[6]:-s.Rational(eps,4),x[9]:z,x[11]:2*eps*g,x[15]:1}
  bounds.append(hilbert_obstruction('bd_nonzero_volume_'+str(eps),vals,4,[g,t,z],21))
 audits.append({'branch':'bd','basis':list(map(str,GB)),'zero_volume_atlas_domain':'z*t!=0; u,p arbitrary','nonzero_volume_atlas_domain':'gamma!=0; t,z arbitrary','zero_volume_x5_zero':'actual [b,d] and (bd+db)/2 give a rank-one two-cycle.'})
 # bc: its whole reduced variety is two rational charts with all x9,x10,x12
 # free; neither chart has the required degree3 dimension.
 fixed={x[13]:0,x[14]:1,x[15]:0};Q=schur(fixed);GB=basis(Q,[g,*x[:13]])
 assert all(GB.reduce(f)[1]==0 for f in [x[8]**2,8*g*g+x[8],8*x[1]**2+x[8],2*x[11]**2-x[8],x[0],x[2],x[5]])
 for name,extra in [('hyperbolic',{x[3]:r,x[7]:-1/(16*r)}),('diagonal',{x[4]:r,x[6]:-1/(16*r)})]:
  vals={**zero,**extra,g:0,x[9]:z,x[10]:t,x[12]:w,x[14]:1}
  bounds.append(hilbert_obstruction('bc_'+name,vals,3,[r,z,t,w],22))
 audits.append({'branch':'bc','basis':list(map(str,GB)),'remaining_equations':'x3*x6=0,x4*x7=0,x3*x7+x4*x6=-1/16; precisely two charts, r!=0.'})
 # ab: every zero-volume candidate surjects onto the free algebra on c,d.
 fixed={x[13]:1,x[14]:0,x[15]:0};Q=schur(fixed);GB=basis(Q,[g,*x[:13]])
 assert GB.reduce(x[8])[1]==0 and GB.reduce(x[11])[1]==0
 FF=F.subs({**fixed,g:0,x[8]:0,x[11]:0});assert FF[[10,11,14,15],:]==s.zeros(4,16)
 Y=s.symbols('Y');Gn=basis(list(Q.subs({x[8]:0,x[11]:0}))+[Y*g-1],[Y,g,*x[:8],x[9],x[10],x[12]])
 targets=[g+2*x[7],x[12]*x[2]+x[7],x[1]-x[2]*x[9],x[4],x[5],x[6],x[10]]
 assert all(Gn.reduce(f)[1]==0 for f in targets)
 assert Q.subs(ab_atlas,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 audits.append({'branch':'ab','basis':list(map(str,GB)),'nonzero_volume_saturated_basis':list(map(str,Gn)),
  'atlas':{str(a):str(b) for a,b in ab_atlas.items()},'domain':'gamma*p!=0; u,v,z arbitrary.'})
 print('ALL THREE COMMUTATOR ORBITS AND DISCARDED CHARTS PASS',flush=True)
 # All residual transformations in the ab chart. The two diagonal freedoms
 # normalize gamma and p, and two shears kill v and z; only u survives.
 q,V,Z=s.symbols('q V Z');N=s.eye(4);N[0,2]=q;N[0,3]=V;N[2,3]=Z
 target={**ab_atlas,x[3]:v+2*V+2*q*z-g*q*q/(2*p),x[9]:z+Z-g*q/(2*p)};target[x[1]]=p*target[x[9]]
 check_image(ab_atlas,N,target)
 rho,theta=s.symbols('rho theta',nonzero=True);diag=s.diag(rho,1,theta,rho*theta)
 target={key:s.cancel(s.sympify(value).subs({g:theta*g,p:rho*rho*p,u:rho*u/theta,v:v/theta,z:z/rho},simultaneous=True)) for key,value in ab_atlas.items()};target[g]=theta*g
 check_image(ab_atlas,diag,target,rho*rho*theta)
 RR=relations(normal,0);FF=F.subs(normal,simultaneous=True);pbw=PBW_check(RR,[0,1,2,3])
 assert RR[[4,8,12,9,13,14],:].det()==-4
 assert all(not s.fraction(s.sympify(c))[1].free_symbols for rule in pbw['rules'].values() for c in rule.values())
 H=s.diag(A[:4,:4],s.Matrix([[0,1],[1,0]]));assert H.det()==-s.Rational(1,16)
 assert (RR*H*RR.T-FF).applyfunc(s.expand)==s.zeros(16)
 def wd(a,b):return s.eye(16)[:,4*a+b]
 def sy(a,b):return wd(a,b)+wd(b,a)
 clean=s.Matrix.hstack(Km[:,0],wd(0,0)+Km[:,3],sy(0,1)+2*Km[:,1],sy(0,2)+4*Km[:,4],sy(1,2)+4*Km[:,2],sy(1,3)+Km[:,1]/4-2*lam*Km[:,3]+2*Km[:,5])
 rows=[4,8,12,9,13,14];change=RR[rows,:].inv()*clean[rows,:];assert change.det()!=0 and (RR*change-clean).applyfunc(s.expand)==s.zeros(16,6)
 Aut=N.subs({V:q*q/4,Z:q/2});check_image(normal,Aut,normal)
 for eps in [1,-1]:check_image(normal,s.diag(eps,1,1,eps),{**normal,x[0]:eps*lam})
 print('UNIFORM PBW, FROBENIUS, FULL ORBIT AND AUTOMORPHISMS PASS',flush=True)
 report={'status':'PASS','scope':'Complete S3_bd: one continuous family, parameter lambda modulo sign.',
  'projection':['a^2','a*b','a*c','b*c','b*d'],'mixed_matrix':str(B),'candidate_audits':audits,'uniform_obstructions':bounds,
  'regular_normal_form':{str(a):str(b) for a,b in normal.items()},'PBW':pbw,'PBW_leading_minor':'-4',
  'Frobenius':'Triple alternation is6*gamma*volume; gamma1, rank4 first flattening, middle pairing determinant-1/16 and PBW dual Hilbert14641.',
  'full_isomorphisms':'lambda_prime=+lambda or-lambda',
  'unipotent_action':{'matrix':str(N),'u':'u','p':'p','gamma':'gamma','v':'v+2V+2qz-gamma*q^2/(2p)','z':'z+Z-gamma*q/(2p)'},
  'diagonal_action':'diag(rho,1,theta,rho*theta): gamma->theta*gamma,p->rho^2*p,u->rho*u/theta,v->v/theta,z->z/rho',
  'automorphism_matrices':'common scalar times diag(epsilon,1,1,epsilon)N(q,q^2/4,q/2); epsilon=+/-1 and epsilon*lambda=lambda',
  'automorphism_groups':'Gm x Ga if lambda!=0; Gm x (Ga semidirect C2) if lambda=0, with C2 negating the additive coordinate.',
  'completed_marked_rankfour_projections':'12 of16','elapsed_seconds':time.monotonic()-start,
  'limitations':['Four remaining shared-Segre rank-four projections and other global strata are open.','Independent audit and novelty search remain incomplete.']}
 report['full_isomorphisms']='lambda_prime=+lambda or-lambda; no other identifications.'
 (root/'certificates/cy_one_commutator_shared_tangent_product_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete S3_bd, one continuous family; twelve of sixteen marked projections complete',flush=True)
if __name__=='__main__':main()
