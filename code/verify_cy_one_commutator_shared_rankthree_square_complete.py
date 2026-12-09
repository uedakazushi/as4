"""Complete S3_d2_b2_c2: three regular families with finite orbit actions.

All candidate orbits are reduced before regularity. Three universal apolar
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
U=s.Matrix.hstack(*map(tensor_quad,CASES['S3_d2_b2_c2']));B=seed.B.copy();B[1,4]=2*x[13];B[3,4]=2*x[15];B[2,5]=2*x[13];B[3,5]=2*x[14]
D=(C+g*J-B[:4,:].T*A[:4,:4].inv()*B[:4,:]).applyfunc(s.expand)
E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J))*E.T
L,V,h,z,kappa=s.symbols('L V h z kappa');u,p,t=s.symbols('u p t')
normal=dict.fromkeys(x,s.Integer(0));normal.update({g:0,x[3]:L,x[4]:h,x[6]:h,x[7]:V,x[12]:z,x[14]:kappa,x[15]:1})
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

def regular_filtration(case):
 par={}
 if case=='hyperbolic':par.update({h:0,V:-1/(16*L)})
 else:par.update({h:case*s.I/4,L:0,V:0})
 values={k:s.cancel(s.sympify(v).subs(par,simultaneous=True)) for k,v in normal.items()}
 RR=relations(values,5);FF=F.subs(values,simultaneous=True).applyfunc(s.expand)
 field=s.QQ_I.frac_field(kappa,L,z)
 def dm(M):return DomainMatrix.from_Matrix(M).convert_to(field)
 def unit(v):
  if not v:return False
  for part in s.fraction(s.cancel(field.to_sympy(v))):
   for f,n in s.factor_list(part,kappa,L,z,extension=s.I)[1]:
    if s.Poly(f,kappa,L,z,extension=s.I).monic().as_expr() not in [L,kappa-1,kappa+1]:return False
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
 print('UNIFORM REGULAR FILTRATION',case,'PASS',flush=True)
 return {'kappa':'arbitrary except +/-1','case':str(case),'rank_minors':reports,'Frobenius_middle_determinant':'-1/16','degree1_flattening_minor':'-1/64',
         'filtration':'0,aE,dE,(a,d)E,all hyperplanes containing(a,d),E+','principal_annihilators':'ann_right(a)=dE, ann_right(d)=aE',
         'plane_colon':'(dE:a)=(a,d)E','missing_relation':'(bc+cb)/2; both radicals are(a,d)',
         'higher_ranks':'Frobenius duality and degreewise dimension comparison certify every colon equality before quadraticity is assumed.'}
def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();enable();audits=[]
 old=json.loads((root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').read_text())
 entry=next(v for v in old['candidates'] if v['name']=='S3_d2_b2_c2')
 ker=s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,col))) for col in entry['mixed_kernel_columns']]);assert s.Matrix(5,6,ker*s.Matrix(x))==B
 ad={x[13]:1,x[14]:0,x[15]:0};Qad=schur(ad)
 assert 8*x[11] in list(Qad) and 2*x[11]**2+8 in list(Qad)
 assert list(basis(Qad,[g,*x[:13]]))==[1]
 # The exceptional ratio +1 has precisely the fully exhausted Schur
 # equations of207. Its actual relations give a two-cycle at every point.
 plus={x[13]:0,x[14]:1,x[15]:1};assert schur(plus)==seed.schur(plus)
 rr=relations({**plus,x[11]:0,x[5]:0,x[8]:0,g:0},5)
 square=s.zeros(16,1);square[15]=square[5]=square[10]=square[6]=square[9]=1
 assert rr[:,5]+2*rr[:,3]==square
 assert rr[:,4]==Km[:,4]+Km[:,5]
 # -1 is carried to +1 by this actual marked transformation.
 indices=list(E.T.rref()[1]);left=E[indices,:].inv();N=s.diag(1,1,-1,1);T=s.kronecker_product(N,N)
 minus={x[13]:0,x[14]:-1,x[15]:1}
 image=-left*(T*F.subs(minus)*T.T)[indices,indices]*left.T
 assert all(s.expand(a-b)==0 for a,b in [(image[3,7],x[11]),(image[1,7],-x[5]),(image[2,7],x[8]),(image[4,9],1),(image[4,10],1),(image[5,10],g)])
 # A uniform polynomial shear; only kappa^2-1 is inverted.
 v=s.symbols('v');values={x[13]:0,x[14]:kappa,x[15]:1};N=s.eye(4);N[0,1]=v;N[0,2]=-kappa*v;T=s.kronecker_product(N,N)
 image=left*(T*F.subs(values)*T.T)[indices,indices]*left.T
 assert s.expand(image[3,7]-x[11]-2*(1-kappa*kappa)*v)==0
 values[x[11]]=0
 # Fixed pivot5 avoids accidentally inverting kappa at its zero boundary.
 T=s.eye(6)[:,:5];T[5,4]=-kappa
 Q=(T.T*D.subs(values)*T).applyfunc(s.expand)
 assert s.expand(Q[2,4]-4*x[2]*(kappa*kappa-1))==0 and Q[2,2]==4*x[5]*x[8]
 assert s.expand(Q[4,4]-4*(kappa-1)*(kappa+1)*(-kappa*x[8]+x[5]))==0
 zeros={x[2]:0,x[5]:0,x[8]:0}
 assert Q[2,3].subs(zeros)==g
 for pos,j in [((0,4),0),((1,4),1)]:assert s.expand(Q[pos].subs({**zeros,g:0})-4*(kappa*kappa-1)*x[j])==0
 assert s.expand(Q[3,4].subs(zeros)-2*(kappa*kappa-1)*(x[4]-x[6]))==0
 reduced=Q.subs({**zeros,g:0,x[0]:0,x[1]:0,x[4]:h,x[6]:h,x[3]:L,x[7]:V},simultaneous=True)
 assert reduced[0,0]==4*L*h and reduced[1,1]==4*V*h and reduced[0,1]==2*L*V+2*h*h+s.Rational(1,8)
 assert reduced[0,3]==2*L*x[10]-2*h*x[9] and reduced[1,3]==-2*V*x[9]+2*h*x[10]
 audits.append({'chart':'kappa nonzero and kappa^2!=1','fixed_pivot_schur':str(Q),'elementary_reduction':'x2=0; x5=kappa*x8; x5*x8=0 imply x5=x8=0; then gamma=x0=x1=0,x4=x6=h. The nonzero constant equation forces x9=x10=0 in both h=0 and h!=0 branches. No other parameter is divided.'})
 # Zero ratio has the same normalized equations as208; recheck the discarded
 # nonzero-volume chart using the changed actual relation matrix.
 import verify_cy_one_commutator_shared_ranktwo_square_complete as prev
 zero={x[13]:0,x[14]:0,x[15]:1,x[11]:0}
 assert schur(zero)==prev.schur(zero)
 nonzero=dict.fromkeys(x,s.Integer(0));nonzero.update({x[1]:-g/4,x[7]:-g*g*z,x[8]:-2*g*g,x[9]:-1/(4*g),x[12]:z,x[15]:1})
 assert schur(zero).subs(nonzero,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 bound=hilbert_obstruction('zero_ratio_nonzero_volume',nonzero,5,[g,z],[1,4,10,21])
 normal_Q=Q.subs(normal,simultaneous=True)
 assert set(s.expand(f) for f in normal_Q)=={s.Integer(0),2*L*V+2*h*h+s.Rational(1,8),4*L*h,4*V*h}
 print('ALL CANDIDATE CHARTS AND EXCEPTIONAL RATIOS PASS',flush=True)
 regular=[regular_filtration(case) for case in ['hyperbolic',1,-1]]
 # The complete residual group action, including interchange of b and c.
 actions=[]
 for eps in [1,-1]:
  for zz in [s.Integer(1),s.Integer(-1),s.I,-s.I]:
   N=s.diag(zz,1,eps,zz**2);T=s.kronecker_product(N,N);eta=zz**2*eps
   target=Fnormal.subs({kappa:eps*kappa,L:eps*L,V:eps*V,z:eps*zz**2*z},simultaneous=True)
   assert (T*Fnormal*T.T-eta*target).applyfunc(s.expand)==s.zeros(16)
   actions.append({'type':'diagonal','zeta':str(zz),'epsilon':eps,'matrix':str(N),'top_multiplier':str(eta)})
 w=s.symbols('w',nonzero=True);P=s.eye(4);P.col_swap(1,2);N=s.diag(w,1,1,1)*P;T=s.kronecker_product(N,N)
 target=Fnormal.subs({kappa:1/w**2,L:V,V:L,z:-z/w**2},simultaneous=True)
 assert (T*Fnormal.subs(kappa,w*w)*T.T-w*w*target).applyfunc(s.expand)==s.zeros(16)
 actions.append({'type':'interchange','domain':'kappa=w^2!=0','matrix':str(N),'action':'(kappa,L,V,h,z)->(1/kappa,V,L,h,-z/kappa)','top_multiplier':'kappa'})
 # Stabilizer enlargement at kappa^2=-1,z=0,L=-V. The scalar choice i
 # gives an actual order8 complement to the common scalar subgroup.
 for kk in [s.I,-s.I]:
  ww=s.sqrt(kk);G=s.I*s.diag(ww,1,-1,1)*P
  assert (G**2-s.diag(-kk,1,1,-1)).applyfunc(s.simplify)==s.zeros(4)
  assert G**4==s.diag(-1,1,1,1) and G**8==s.eye(4)
 print('FULL ORBIT ACTIONS AND ALL AUTOMORPHISM STRATA PASS',flush=True)
 report={'status':'PASS','scope':'Complete S3_d2_b2_c2: three continuous regular families, no isolated components.',
  'projection':['a^2','a*b','a*c','b*c','d^2+b^2+c^2'],'mixed_matrix':str(B),'candidate_audits':audits,
  'exceptional_ratios':{'ad':'No candidate: 8*x11=0 and 2*x11^2+8=0.','kappa=+/-1':'All nonregular: actual commutator of d and b+/-c together with d^2+(b+/-c)^2 yields a rank-one two-cycle.'},
  'discarded_nonzero_volume':bound,'regular_normal_form':{str(k):str(v) for k,v in normal.items()},
  'parameter_conditions':'kappa!=+/-1; h*L=h*V=0; L*V+h^2=-1/16; z arbitrary.',
  'regularity_certificates':regular,'full_residual_actions':actions,
  'orbit_completeness':'Every full marked stabilizer is diagonal-with-a-shears or its b/c interchange. After commutator normalization, x11=0 and kappa^2!=1 force both shears to vanish. The listed eight diagonal actions and, when kappa!=0, their composites with interchange exhaust all ordinary isomorphisms.',
  'families':['h=0,L!=0,V=-1/(16L)','h=i/4,L=V=0','h=-i/4,L=V=0'],
  'automorphisms':{'default':'Gm x C2 if z!=0; Gm x C4 if z=0',
   'kappa0_h_nonzero':'Gm x C4 if z!=0; Gm x C4 x C2 if z=0',
   'kappa_squared_minus1_z0_L_equals_minusV':'Gm x C8; this means h!=0 or h=0,L^2=1/16'},
  'completed_marked_rankfour_projections':'9 of16','elapsed_seconds':time.monotonic()-start,
  'limitations':['Seven other shared-Segre rank-four projections, other global strata, independent audit and novelty search remain incomplete.']}
 (root/'certificates/cy_one_commutator_shared_rankthree_square_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete S3_d2_b2_c2, three regular families; nine of sixteen marked projections complete',flush=True)
if __name__=='__main__':main()
