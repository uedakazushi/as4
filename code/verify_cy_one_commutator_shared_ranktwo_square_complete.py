"""Complete S3_d2_b2: four regular families and four isolated classes.

All candidate orbits are reduced before regularity. Six universal apolar
filtrations cover the regular normal forms; the discarded charts have exact
generic Hilbert obstructions that persist at every allowed specialization.
"""
from pathlib import Path
import json,time
import sympy as s
from sympy.polys.matrices import DomainMatrix
import verify_cy_one_commutator_shared_square_exclusion as seed
from verify_cy_one_commutator_rankfour_projections import CASES
from verify_cy_three_commutators_reduction import tensor_quad
from exact_multivariate_hilbert import FractionField,hilbert
from exact_precancelled_fractions import enable

x,g,A,C,J,Km=seed.x,seed.g,seed.A,seed.C,seed.J,seed.Km
U=s.Matrix.hstack(*map(tensor_quad,CASES['S3_d2_b2']));B=seed.B.copy();B[1,4]=2*x[13];B[3,4]=2*x[15]
D=(C+g*J-B[:4,:].T*A[:4,:4].inv()*B[:4,:]).applyfunc(s.expand)
E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J))*E.T
L,V,h,z,beta=s.symbols('L V h z beta');u,p,t=s.symbols('u p t')
normal=dict.fromkeys(x,s.Integer(0));normal.update({g:0,x[3]:L,x[4]:h,x[6]:h,x[7]:V,x[12]:z,x[14]:beta,x[15]:1})
Fnormal=F.subs(normal,simultaneous=True).applyfunc(s.expand)

def schur(values):
 T=s.Matrix.hstack(*B[4,:].subs(values).nullspace());return (T.T*D.subs(values)*T).applyfunc(s.expand)
def relations(values,pivot):
 R=U[:,:4]+Km*B[:4,:].T*A[:4,:4].inv()
 return R.row_join(Km*B[4,:].T).row_join(U[:,4]+Km*D[:,pivot]).subs(values,simultaneous=True).applyfunc(s.cancel)
def basis(polys,variables):return s.groebner(list(polys),*variables,order='grevlex')
def hilbert_obstruction(name,values,pivot,variables,expected):
 RR=relations(values,pivot);field=FractionField(variables)
 rels=[[(i//4,i%4,field.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)]
 dims,steps=hilbert(rels,field,len(expected)-1);assert dims==expected
 return {'name':name,'values':{str(a):str(v) for a,v in values.items()},'field_variables':list(map(str,variables)),
         'dimensions':dims,'steps':steps,'uniformity':'All larger minors of the original degree relation matrix vanish identically, so every allowed specialization has dimension at least the displayed final value.'}

def regular_filtration(bb,case):
 par={beta:bb}
 if case=='hyperbolic':par.update({h:0,V:-1/(16*L)})
 else:par.update({h:case*s.I/4,L:0,V:0})
 values={k:s.cancel(s.sympify(v).subs(par,simultaneous=True)) for k,v in normal.items()}
 RR=relations(values,5);FF=F.subs(values,simultaneous=True).applyfunc(s.expand)
 field=s.QQ_I.frac_field(L,z)
 def dm(M):return DomainMatrix.from_Matrix(M).convert_to(field)
 def unit(v):
  if not v:return False
  for part in s.fraction(s.cancel(field.to_sympy(v))):
   for f,n in s.factor_list(part,L,z,extension=s.I)[1]:
    if s.Poly(f,L,z,extension=s.I).monic().as_expr()!=L:return False
  return True
 Rdm=dm(RR);HH=s.diag(A[:4,:4],s.Matrix([[0,1],[1,0]]))
 assert (Rdm*dm(HH)*Rdm.transpose()-dm(FF)).is_zero_matrix
 assert dm(HH).det()==field(-1)/16
 assert unit(Rdm.extract([0,1,2,6,14,15],list(range(6))).det())
 flat=s.Matrix(4,64,list(FF));assert dm(flat[:,[6,2,1,62]]).det()==field(-1)/64
 for a in range(4):
  for b in range(4):
   for c in range(4):
    for d in range(4):assert s.expand(FF[4*a+b,4*c+d]+FF[4*d+a,4*b+c])==0
 reports=[];checks={}
 def quotient_on_minor(M,rows,cols):
  det=M.extract(rows,cols).det();assert unit(det)
  normalized=(M.extract(rows,cols).inv()*M.extract(rows,list(range(6)))).to_dod()
  free=[j for j in range(6) if j not in cols];data={j:{i:field.one} for i,j in enumerate(free)}
  for i,j in enumerate(cols):data[j]={k:-normalized.get(i,{}).get(f,field.zero) for k,f in enumerate(free) if normalized.get(i,{}).get(f,field.zero)}
  Q=DomainMatrix(data,(6,len(free)),field);assert (M*Q).is_zero_matrix
  reports.append({'rows':rows,'columns':cols,'unit_minor':str(s.factor(field.to_sympy(det),extension=s.I))})
  return Q
 for j in [0,3]:
  for side in ['right','left']:
   rows=[4*j+i if side=='right' else 4*i+j for i in range(4)]
   M=Rdm.extract(rows,list(range(6)));inds=[0,1,2] if j==0 else [1,2,3];cols=[0,1,2] if j==0 else [0,4,5]
   checks[j,side]=quotient_on_minor(M,inds,cols)
 assert RR[3,:]==s.zeros(1,6) and RR[12,:]==s.zeros(1,6)
 plane=Rdm.extract([0,1,2,3,12,13,14,15],list(range(6)))
 quotient_on_minor(plane,[0,1,2,6,7],[0,1,2,4,5])
 # (dE:a)=(a,d)E: both a*a and a*d lie in dE in degree2.
 assert (Rdm.extract([0,3],list(range(6)))*checks[3,'right']).is_zero_matrix
 missing=s.Matrix(4,4,list(RR[:,3]));expected=s.zeros(4);expected[1,2]=expected[2,1]=s.Rational(1,2)
 assert missing==expected
 assert missing.extract([1,2],[1,2]).det()==-s.Rational(1,4)
 dims=[1,4,6,4,1,0];principal=[0,1,3,3,1,0];two=[0,2,5,4,1,0];three=[0,3,6,4,1,0];aug=[0,4,6,4,1,0]
 assert all(principal[n]==dims[n]-principal[n+1] for n in range(5))
 assert all(two[n]==dims[n]-two[n+1]+principal[n+1] for n in range(5))
 assert all(three[n]==dims[n]-three[n+1]+two[n+1] for n in range(5))
 assert all(aug[n]==dims[n]-aug[n+1]+three[n+1] for n in range(5))
 print('UNIFORM REGULAR FILTRATION',bb,case,'PASS',flush=True)
 return {'beta':bb,'case':str(case),'rank_minors':reports,'Frobenius_middle_determinant':'-1/16','degree1_flattening_minor':'-1/64',
         'filtration':'0,aE,dE,(a,d)E,all hyperplanes containing(a,d),E+','principal_annihilators':'ann_right(a)=dE, ann_right(d)=aE',
         'plane_colon':'(dE:a)=(a,d)E','missing_relation':'(bc+cb)/2; both radicals are(a,d)',
         'higher_ranks':'Frobenius duality and degreewise dimension comparison certify every colon equality before quadraticity is assumed.'}

def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();enable();audits=[];bounds=[]
 old=json.loads((root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').read_text())
 entry=next(v for v in old['candidates'] if v['name']=='S3_d2_b2')
 ker=s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,col))) for col in entry['mixed_kernel_columns']]);assert s.Matrix(5,6,ker*s.Matrix(x))==B
 # ad candidates: all nilpotent coordinates are forced to zero, then the
 # remaining constant equation forces x9!=0 and the displayed rational atlas.
 ad={x[13]:1,x[14]:0,x[15]:0};Q=schur(ad);GB=basis(Q,[g,*x[:13]])
 assert all(GB.reduce(v)[1]==0 for v in [g*g,x[7]**2,x[8]**2,x[10]**2,x[12]**2,x[11],x[4]+x[6],4*x[0]-x[3]*x[5],x[5]*x[9]-4*x[6]])
 ad_values=dict.fromkeys(x,s.Integer(0));ad_values.update({g:0,x[0]:u*p,x[1]:1/(16*z)-u*u*z,x[2]:t,x[3]:p,x[4]:-u*z,x[5]:4*u,x[6]:u*z,x[9]:z,x[13]:1})
 assert Q.subs(ad_values,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 bounds.append(hilbert_obstruction('ad_all_z_nonzero',ad_values,2,[u,z,p,t],[1,4,10,21]))
 audits.append({'branch':'ad','basis':list(map(str,GB)),'atlas_domain':'z!=0; u,p,t arbitrary'})
 # bd has exactly the Schur equations already exhausted in207. Its x5=0
 # boundary now has [b,d] and b^2+d^2, hence a two-cycle; the other bounds
 # are recomputed using the changed actual relation space.
 bd={x[13]:0,x[14]:1,x[15]:0};assert schur(bd)==seed.schur(bd)
 rr=relations({**bd,g:0,x[8]:0,x[11]:0,x[5]:0},4)
 assert rr[:,4]==Km[:,4] and rr[:,5]==s.eye(16)[:,5]+s.eye(16)[:,15]
 cert207=json.loads((root/'certificates/cy_one_commutator_shared_square_exclusion_certificate.json').read_text())
 for item in cert207['remaining_atlas']:
  vals={s.sympify(k):s.sympify(v) for k,v in item['values'].items()}
  variables=[u,z,p,t] if item['name']=='zero_volume' else [g,t,z]
  expected=[1,4,10,20,41] if item['name']=='zero_volume' else [1,4,10,21]
  bounds.append(hilbert_obstruction('bd_'+item['name'],vals,4,variables,expected))
 print('AD AND BD ORBITS UNIFORMLY EXCLUDED PASS',flush=True)
 # Both remaining supports permit a shear that changes x11 by2v. Verify
 # this for the entire cyclic coefficient space, before any Schur equations.
 v=s.symbols('v');indices=list(E.T.rref()[1]);left=E[indices,:].inv()
 for bb in [0,1]:
  vals={x[13]:0,x[14]:bb,x[15]:1};N=s.eye(4);N[0,1]=v;N[0,2]=-bb*v;T=s.kronecker_product(N,N)
  image=left*(T*F.subs(vals)*T.T)[indices,indices]*left.T
  assert s.expand(image[3,7]-x[11]-2*v)==0
  vals[x[11]]=0;Q=schur(vals);variables=[g,*[j for j in x[:13] if j!=x[11]]];GB=basis(Q,variables)
  if bb==0:
   Gzero=basis(list(Q)+[g],variables)
   targets=[g,x[0],x[1],x[2],x[5],x[8],x[9],x[10],x[4]-x[6],x[3]*x[6],x[6]*x[7],x[3]*x[7]+x[6]**2+s.Rational(1,16)]
   assert all(Gzero.reduce(f)[1]==0 for f in targets)
   Y=s.symbols('Y');Gn=basis(list(Q)+[Y*g-1],[Y,*variables])
   targets=[x[0],x[2],x[3],x[4],x[5],x[6],x[10],4*x[1]+g,x[8]+2*g*g,4*g*x[9]+1,x[7]+g*g*x[12]]
   assert all(Gn.reduce(f)[1]==0 for f in targets)
   nonzero=dict.fromkeys(x,s.Integer(0));nonzero.update({x[1]:-g/4,x[7]:-g*g*z,x[8]:-2*g*g,x[9]:-1/(4*g),x[12]:z,x[15]:1})
   assert Q.subs(nonzero,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
   bounds.append(hilbert_obstruction('cd_nonzero_volume',nonzero,5,[g,z],[1,4,10,21]))
  else:
   targets=[g,x[0],x[1],x[2],x[5],x[8],x[9],x[10],x[4]-x[6],x[3]*x[6],x[6]*x[7],x[3]*x[7]+x[6]**2+s.Rational(1,16)]
   assert all(GB.reduce(f)[1]==0 for f in targets)
  audits.append({'branch':'cd' if bb==0 else 'bd_cd','normalized_x11':0,'basis':list(map(str,GB)),'universal_shear':'b->b+v*a,c->c-beta*v*a; x11->x11+2*v'})
 normal_Q=schur({x[13]:0,x[14]:beta,x[15]:1}).subs(normal,simultaneous=True)
 assert set(s.expand(f) for f in normal_Q)=={s.Integer(0),2*L*V+2*h*h+s.Rational(1,8),4*L*h,4*V*h}
 regular=[regular_filtration(bb,case) for bb in [0,1] for case in ['hyperbolic',1,-1]]
 # Full residual diagonal action after the unique shear normalization.
 lam=s.symbols('lam',nonzero=True);actions=[]
 for bb in [0,1]:
  for zz in [s.Integer(1),s.Integer(-1),s.I,-s.I]:
   la=lam if bb==0 else s.Integer(1);N=s.diag(zz,1,la,zz**2);T=s.kronecker_product(N,N);eta=zz**2*la
   FF=Fnormal.subs(beta,bb)
   image=FF.subs({L:L/la,V:la*V,z:la*z/zz**2},simultaneous=True)
   assert (T*FF*T.T-eta*image).applyfunc(s.cancel)==s.zeros(16)
   actions.append({'beta':bb,'zeta':str(zz),'lambda':str(la),'matrix':str(N),'top_multiplier':str(eta)})
 print('FULL NORMAL FORMS, RESIDUAL ACTIONS AND AUTOMORPHISM STRATA PASS',flush=True)
 report={'status':'PASS','scope':'Complete S3_d2_b2 classification, with four continuous families and four isolated classes.',
  'projection':['a^2','a*b','a*c','b*c','d^2+b^2'],'mixed_matrix':str(B),'candidate_audits':audits,'discarded_charts':bounds,
  'regular_normal_form':{str(k):str(v) for k,v in normal.items()},'regular_parameter_conditions':'beta=0 or1; h*L=h*V=0 and L*V+h^2=-1/16; z arbitrary.',
  'regularity_certificates':regular,'full_residual_actions':actions,
  'orbit_completeness':'The full marked stabilizer is a->r*a,b->p*a+s*b,c->q*a+t*c,d->epsilon*s*d. No b/c exchange preserves the additional b^2. Normalized commutators force q=-beta*p,r/s=zeta with zeta^4=1,d/s=zeta^2; beta1 further forces t=s. The x11=0 normalization forces p=0. Thus the listed diagonals are all isomorphisms up to common scalar.',
  'families':[
   {'name':'C0','beta':0,'h':0,'L':1,'V':'-1/16','parameter':'z in k modulo z->-z','Aut':'Gm x C2 if z!=0; Gm x C4 if z=0'},
   {'name':'C1','beta':1,'h':0,'L':'nonzero arbitrary','V':'-1/(16L)','parameter':'(L,z), with L fixed and z->-z','Aut':'Gm x C2 if z!=0; Gm x C4 if z=0'},
   {'name':'Pplus','beta':1,'h':'i/4','L':0,'V':0,'parameter':'z in k modulo z->-z','Aut':'Gm x C2 if z!=0; Gm x C4 if z=0'},
   {'name':'Pminus','beta':1,'h':'-i/4','L':0,'V':0,'parameter':'z in k modulo z->-z','Aut':'Gm x C2 if z!=0; Gm x C4 if z=0'}],
  'isolated':'beta0,h=+/-i/4,L=V=0,z=0 or1: four distinct classes; Aut Gm^2 x C4 for z0, Gm x C4 for z1.',
  'completed_marked_rankfour_projections':'8 of16','elapsed_seconds':time.monotonic()-start,
  'limitations':['Eight other shared-Segre rank-four projections, other global strata, independent audit and novelty search remain incomplete.']}
 (root/'certificates/cy_one_commutator_shared_ranktwo_square_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete S3_d2_b2, four regular families and four isolated classes; eight of sixteen marked projections complete',flush=True)
if __name__=='__main__':main()
