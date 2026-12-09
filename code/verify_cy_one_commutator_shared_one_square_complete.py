"""Complete S3_b2: twelve commutator orbits, exactly one regular class."""
from pathlib import Path
from itertools import permutations
import json,time
import sympy as s
import verify_cy_one_commutator_shared_square_exclusion as seed
import verify_cy_one_commutator_shared_tangent_product_complete as oldbd
from verify_cy_one_commutator_rankfour_projections import CASES
from verify_cy_three_commutators_reduction import tensor_quad
from verify_cy_two_commutators_disjoint_segre import PBW_check
from exact_multivariate_hilbert import FractionField,hilbert
from exact_precancelled_fractions import enable
x=s.symbols('x0:19');g=seed.g;A,C,J,Km=seed.A,seed.C,seed.J,seed.Km
U=s.Matrix.hstack(*map(tensor_quad,CASES['S3_b2']))
B=s.Matrix([[x[0],x[1],x[2],(x[4]-x[6])/2,x[5]/2,x[8]/2],
 [x[3],x[4],x[5],2*x[14]-x[9],2*x[15],x[11]],
 [x[6],x[7],x[8],x[10],x[11],0],
 [x[9],x[10],x[11],x[12],2*x[18],0],list(x[13:])])
D=(C+g*J-B[:4,:].T*A[:4,:4].inv()*B[:4,:]).applyfunc(s.expand)
E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J))*E.T
zero=dict.fromkeys(x,s.Integer(0));u,v,p,h,t,z,m=s.symbols('u v p h t z m')
ORBIT={'ab':(1,0,0,0,0,0),'ac':(0,1,0,0,0,0),'ab_ac':(1,1,0,0,0,0),'bc':(0,0,0,1,0,0),
 'ad':(0,0,1,0,0,0),'bd':(0,0,0,0,1,0),'cd':(0,0,0,0,0,1),'bd_cd':(0,0,0,0,1,1),
 'ad_bc':(0,0,1,1,0,0),'bd_ac':(0,1,0,0,1,0),'cd_ab':(1,0,0,0,0,1),'bd_cd_ab':(1,0,0,0,1,1)}
atlas={**zero,x[0]:p*h/4,x[1]:u,x[2]:g*p/16,x[3]:p,x[6]:h,x[7]:v,x[8]:g/4,x[9]:4,x[14]:1}
normal={**zero,g:1,x[8]:s.Rational(1,4),x[9]:4,x[14]:1}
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
def obstruction(name,values,pivot,variables,last):
 assert schur({a:values[a] for a in x[13:]}).subs(values,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 R=relations(values,pivot);K=FractionField(variables)
 rels=[[(i//4,i%4,K.from_sympy(R[i,j])) for i in range(16) if R[i,j]] for j in range(6)]
 dims,steps=hilbert(rels,K,3);assert dims==[1,4,10,last]
 return {'name':name,'values':{str(a):str(b) for a,b in values.items()},'variables':list(map(str,variables)),
  'dimensions':dims,'steps':steps,'uniformity':'Every larger minor of the original degree3 relation matrix vanishes identically, so this is a lower bound at every allowed specialization.'}
def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();enable();audits=[];bounds=[]
 cert=json.loads((root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').read_text())
 entry=next(c for c in cert['candidates'] if c['name']=='S3_b2')
 ker=s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,col))) for col in entry['mixed_kernel_columns']]);assert s.Matrix(5,6,ker*s.Matrix(x))==B
 for a in range(4):
  for b in range(4):
   for c in range(4):
    for d in range(4):assert s.expand(F[4*a+b,4*c+d]+F[4*d+a,4*b+c])==0
  for other in [(b,c,d) for b in range(4) for c in range(b+1,4) for d in range(c+1,4)]:
   total=sum((-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))*F[4*a+perm[0],4*perm[1]+perm[2]] for perm in permutations(other))
   assert s.expand(total-(6*g*(-1)**a if a not in other else 0))==0
 # The free quotient condition is an identity on the whole coefficient space.
 assert F.subs({x[18]:0,g:0,x[8]:0,x[11]:0})[[10,11,14,15],:]==s.zeros(4,16)
 variables=[g,*x[:13]];Y=s.symbols('Y')
 # bd+ac has no single entry forcing x11=0; keep its entire ideal here.
 Q=schur(fixed('bd_ac'));GB=basis(Q,variables)
 assert all(GB.reduce(f)[1]==0 for f in [g*g,x[8]**2,x[11]**2])
 audits.append({'branch':'bd_ac','basis':list(map(str,GB)),'nilpotents':['g^2','x8^2','x11^2'],'conclusion':'free quotient on c,d'})
 print('FULL NONDECOMPOSABLE bd+ac IDEAL PASS',flush=True)
 for name,power in [('ad',2),('ad_bc',1),('ab_ac',2),('bc',3)]:
  Q=schur(fixed(name));assert 2*x[11]**2 in list(Q)
  GB=basis(Q.subs(x[11],0),variables)
  assert GB.reduce(g*g)[1]==0 and GB.reduce(x[8]**power)[1]==0
  audits.append({'branch':name,'x11_squared_entry':True,'basis_after_x11_zero':list(map(str,GB)),
   'nilpotents':['g^2','x8^'+str(power)],'conclusion':'free quotient on c,d'})
 # ab: the only extra boundary has the actual square a^2 in R.
 Q=schur(fixed('ab'));assert 2*x[11]**2 in list(Q);GB=basis(Q.subs(x[11],0),variables);assert GB.reduce(g*g)[1]==0
 Gn=basis(list(Q.subs({x[11]:0,g:0}))+[Y*x[8]-1],[Y,*variables])
 assert all(Gn.reduce(f)[1]==0 for f in [x[5],x[9],x[10],x[12]])
 RR=relations({**fixed('ab'),g:0,x[11]:0,x[5]:0,x[9]:0,x[10]:0,x[12]:0},0);assert RR[:,0]==U[:,0]
 audits.append({'branch':'ab','basis_after_x11_zero':list(map(str,GB)),'x8_nonzero_basis':list(map(str,Gn)),'conclusion':'x8=0 free quotient; x8!=0 actual a^2'})
 # ac: its zero-volume boundary is free; the other part is exactly atlas.
 Q=schur(fixed('ac'));assert 2*x[11]**2 in list(Q);GB=basis(Q.subs(x[11],0),variables);assert GB.reduce(g*g-16*x[8]**2)[1]==0
 Gn=basis(list(Q.subs(x[11],0))+[Y*g-1],[Y,*variables])
 targets=[g-4*x[8],x[4],x[5],x[9]-4,x[10],x[12],4*x[0]-x[3]*x[6],16*x[2]-g*x[3]]
 assert all(Gn.reduce(f)[1]==0 for f in targets)
 assert Q.subs(atlas,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 audits.append({'branch':'ac','basis_after_x11_zero':list(map(str,GB)),'nonzero_volume_basis':list(map(str,Gn)),
  'atlas':{str(a):str(b) for a,b in atlas.items()},'domain':'g!=0; u,v,p,h arbitrary'})
 # bd Schur equations coincide exactly with212; actual relation spaces do not.
 Q=schur(fixed('bd'));assert Q==oldbd.schur({oldbd.x[13]:0,oldbd.x[14]:0,oldbd.x[15]:1})
 for eps in [1,-1]:
  values={**zero,x[0]:t,x[3]:-4*eps*t*z,x[4]:s.Rational(eps,4),x[5]:-8*g*t,x[6]:-s.Rational(eps,4),x[9]:z,x[11]:2*eps*g,x[17]:1}
  bounds.append(obstruction('bd_nonzero_volume_'+str(eps),values,4,[g,t,z],21))
 audits.append({'branch':'bd','coverage':'Exact Schur identity with212, gamma0 implies x8=x11=0; gamma!=0 has its two exhaustive sign charts.','conclusion':'free quotient at gamma0; A3>=21 elsewhere'})
 # Four support positions admit a shear on the entire cyclic space.
 P=s.symbols('P');targets=[g,x[0],x[1],x[2],x[5],x[8],x[9],x[10],x[11],x[4]-x[6],x[3]*x[6],x[6]*x[7],x[3]*x[7]+x[6]**2+s.Rational(1,16)]
 for name in ['cd','bd_cd','cd_ab','bd_cd_ab']:
  vals=fixed(name);N=s.eye(4);N[0,1]=P
  if name.startswith('bd_cd'):N[0,2]=-P
  image=action(vals,N);assert s.expand(image[3,7]-x[11]-2*P)==0
  assert image[4,5:]==B[4,:].subs(vals)
  Q=schur(vals);GB=basis(list(Q)+[x[11]]+([g] if name=='cd' else []),variables)
  assert all(GB.reduce(f)[1]==0 for f in targets)
  target={**zero,x[3]:p,x[4]:h,x[6]:h,x[7]:v,x[12]:m,**vals,g:0}
  DD=D.subs(target,simultaneous=True);Ghv=basis([p*h,h*v,p*v+h*h+s.Rational(1,16)],[p,h,v])
  assert all(Ghv.reduce(a)[1]==0 for a in DD)
  audits.append({'branch':name,'universal_shear':'b->b+P*a'+(', c->c-P*a' if name.startswith('bd_cd') else ''),
   'normalized_zero_basis':list(map(str,GB)),'conclusion':'D=0 and actual last relation b^2 (cd: zero volume only)'})
  if name=='cd':
   Gn=basis(list(Q)+[x[11],Y*g-1],[Y,*variables]);tt=[x[0],x[2],x[3],x[4],x[5],x[6],x[10],x[11],4*x[1]+g,x[7]+g*g*x[12],x[8]+2*g*g,4*g*x[9]+1]
   assert all(Gn.reduce(f)[1]==0 for f in tt)
   values={**zero,x[1]:-g/4,x[7]:-g*g*m,x[8]:-2*g*g,x[9]:-1/(4*g),x[12]:m,x[18]:1}
   bounds.append(obstruction('cd_nonzero_volume',values,5,[g,m],22));audits[-1]['normalized_nonzero_basis']=list(map(str,Gn))
 print('ALL TWELVE SUPPORT ORBITS AND BOUNDARIES PASS',flush=True)
 # Full residual group of the normalized ac commutator.
 P,Q,R,S,T=s.symbols('P Q R S T');N=s.eye(4);N[0,1]=P;N[0,2]=Q;N[0,3]=R;N[1,3]=S;N[2,3]=T
 up=(-16*P**2-8*P*h+6*Q*T*g+16*Q*v-2*R*g+T*g*p+16*u)/16
 pp=p+6*Q;hp=h+4*P+S*g/4;vp=v+T*g/4
 target={**atlas,x[0]:pp*hp/4,x[1]:up,x[2]:g*pp/16,x[3]:pp,x[6]:hp,x[7]:vp}
 check_image(atlas,N,target)
 rho,theta,delta=s.symbols('rho theta delta',nonzero=True);diag=s.diag(rho,rho,theta,delta)
 target={key:s.cancel(s.sympify(value).subs({g:delta*g/rho,p:rho*p/theta,v:theta*v/rho},simultaneous=True)) for key,value in atlas.items()};target[g]=delta*g/rho
 check_image(atlas,diag,target,rho**3*theta)
 RR=relations(normal,1);FF=F.subs(normal);pbw=PBW_check(RR,[0,1,2,3]);assert RR[[4,8,12,9,13,14],:].det()==4
 H=s.diag(A[:4,:4],s.Matrix([[0,1],[1,0]]));assert H.det()==-s.Rational(1,16)
 assert (RR*H*RR.T-FF).applyfunc(s.cancel)==s.zeros(16)
 Aut=N.subs({Q:0,R:-8*P*P,S:-16*P,T:0});check_image(normal,Aut,normal)
 check_image(normal,s.diag(rho,rho,theta,rho),normal,rho**3*theta)
 print('PBW/FROBENIUS AND FULL AUTOMORPHISMS PASS',flush=True)
 report={'status':'PASS','scope':'Complete S3_b2, exactly one isomorphism class of AS-regular algebras.',
  'projection':['a^2','a*b','a*c','b*c','b^2'],'mixed_matrix':str(B),'commutator_orbits':{a:list(b) for a,b in ORBIT.items()},
  'full_marked_group':'a->r*a,b->P*a+s*b,c->Q*a+t*c,d->R*a+S*b+T*c+delta*d, r*s*t*delta!=0; no b/c interchange.',
  'actual_commutator_action':'beta -> s/(r^2*t) * exterior_square(N)*beta',
  'candidate_audits':audits,'uniform_hilbert_obstructions':bounds,'regular_normal_form':{str(a):str(b) for a,b in normal.items()},'PBW':pbw,
  'Frobenius':'Alt234(F)=6*gamma*volume, gamma1; first flattening rank4 and middle pairing determinant-1/16, PBW gives dual Hilbert14641.',
  'automorphisms':'diag(r,r,t,r)*[[1,P,0,-8P^2],[0,1,0,-16P],[0,0,1,0],[0,0,0,1]], r*t!=0; Gm^2 x Ga.',
  'completed_marked_rankfour_projections':'15 of16','elapsed_seconds':time.monotonic()-start,
  'limitations':['S3_b2_c2 and other global strata remain open.','Independent audit and novelty search remain incomplete.']}
 (root/'certificates/cy_one_commutator_shared_one_square_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete S3_b2, one regular class; fifteen of sixteen marked projections complete',flush=True)
if __name__=='__main__':main()
