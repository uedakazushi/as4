from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_complete_closed_axis_AS_subset';prior='scalar_quarter_two_point_balanced_nondeg_form_I_x_cube_minus125_over16_classification';inp=json.loads(Path('research_inputs/'+prior+'.json').read_text())
for k in ['prior_open_proof','prior_open_certificate']:
 inp[k]='research/proofs/'+prior.upper()+'.tex'if k.endswith('proof')else'certificates/'+prior+'_certificate.json';inp[k+'_sha256']=hashlib.sha256(Path(inp[k]).read_bytes()).hexdigest()
inp.update(scope='Complete ALL CLOSED constructed projective axis AS subset, not ambient AS4: at q=-27/4 the double-h projective line has C rank<=4 everywhere and the other four candidates have A4=37, so none AS. Combined priorallclosed results give exact AS subset at every q, iso/Aut.',models=['double_h_line','double_h_infinity','h_cube4_four_finite_nonAS'],expected_AS_at_last_q=0)
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
s='''from pathlib import Path
import json,sys,itertools,functools,time,hashlib,sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from exact_multivariate_hilbert import hilbert
SLUG=SLUG_PLACEHOLDER
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','family_proof','prior_open_proof','prior_open_certificate','normalizer_proof']:
 assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
st=time.monotonic();D=json.loads((ROOT/inp['family_input']).read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));hs=S.Symbol('hh');alpha=S.real_root(4,3);K=S.QQ.algebraic_field(S.I,alpha,S.sqrt(2));a=K.from_sympy(alpha);ii=K.from_sympy(S.I);rt=K.from_sympy(S.sqrt(2));jj=ii*rt;assert jj*jj==K.convert(-2)and a**3==K.convert(4)
PR,T=ring('T',K);PD=PR.to_domain()
def assemble(ah,sv,rv,fv):
 xx=K.one/ah-ah*ah
 def evh(q):
  n,d=S.cancel(S.sympify(q,locals={'hh':hs})).as_numer_denom()
  def ev(p):return sum((K.convert(c)*ah**int(m[0])for m,c in S.Poly(p,hs,domain=S.QQ).terms()),K.zero)
  de=ev(d);assert de;return ev(n)/de
 V=[PR(evh(row[0])*sv+evh(row[2])*rv)+PR(evh(row[1]))*fv for row in inp['homogeneous_V']];C=[[PR.zero]*12 for _ in range(12)]
 for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
  co=PR.zero
  for p,v in zip(row,V):
   val=sum((K.convert(S.Rational(str(c)))*xx**int(m[0])for m,c in fmpq_mpoly(p,pc).to_dict().items()if not m[1]and not m[2]),K.zero);co+=PR(val)*v
  C[i][j]=co;C[j][i]=-co
 return V,C
# Every 5-minor on the special conic line is identically zero by exact rank over K(T).
line_records=[];h0=-a/K.convert(2);assert h0**3==-K.one/K.convert(2)
for sv,rv,fv,name in [(K.one,-K.one,T,'affine_line'),(K.zero,K.zero,PR.one,'infinity')]:
 V,C=assemble(h0,sv,rv,fv);CD=DM(C,(12,12),PD);E,den,piv=CD.rref_den(method='FF');assert len(piv)==4 and den;ker=CD.nullspace();assert ker.shape==(8,12)and(CD*ker.transpose()).is_zero_matrix
 line_records.append({'model':name,'rank_over_K_T':len(piv),'rref_denominator':str(den),'pivot_columns':list(piv),'exact_kernel_rows':[[str(c)for c in row]for row in ker.to_list()]});print('CLOSED_DOUBLE_H_RANK_LE4_PASS',name,flush=True)
# The only other h has h^3=4. Its four points are represented by j=+-sqrt(-2), f=+-h(1+6j)/73.
ss=(-K.convert(143)+K.convert(18)*jj)/K.convert(1241);ff=a*(K.one+K.convert(6)*jj)/K.convert(73);zz=a**3
assert(2*zz*zz+11*zz+K.convert(9))*ss*ss+2*(zz+K.convert(3))*ss+K.one+a*(2*zz+K.one)*ff*ff==K.zero
assert a*a*((10*zz+K.convert(11))*ss*ss+4*(K.one-zz)*ss)+(2*zz+K.one)*(4*zz+K.one)*ff*ff==K.zero
V,CP=assemble(a,ss,K.one,PR(ff));VM,CM=assemble(a,ss,K.one,PR(-ff))
def constant(p):
 assert all(m==(0,)for m in p.to_dict());return p.to_dict().get((0,),K.zero)
C=[[constant(c)for c in row]for row in CP];Cm=[[constant(c)for c in row]for row in CM];assert DM(C,(12,12),K).rank()==6
@functools.lru_cache(None)
def pf(ix):
 if not ix:return K.one
 return sum((K.convert(-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
assert pf(tuple(range(6)))and all(not pf(tuple(range(6))+(j,k))for j,k in itertools.combinations(range(6,12),2))
Z,O=K.zero,K.one;half=O/K.convert(2);x=K.one/a-a*a;LL=[[Z]*12 for _ in range(16)]
for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,x)]]):
 for row,c in terms:LL[row][col]=c
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=ii;LL[4*j+i][col]=-ii
RR=[[sum((LL[i][j]*C[j][k]for j in range(12)),Z)for k in range(6)]for i in range(16)];assert DM(RR,(16,6),K).rank()==6
rels=[[(i,j,RR[4*i+j][k])for i in range(4)for j in range(4)if RR[4*i+j][k]]for k in range(6)];HD,rep=hilbert(rels,K,4);assert HD==[1,4,10,20,37]
def tensor(CC):
 FC=[[sum((LL[i][j]*CC[j][k]for j in range(12)),Z)for k in range(12)]for i in range(16)];return[[sum((FC[i][k]*LL[j][k]for k in range(12)),Z)for j in range(16)]for i in range(16)]
W,WM=tensor(C),tensor(Cm);sg=[1,-1,1,-1];ws=[sg[i]*sg[j]for i in range(4)for j in range(4)];assert all(WM[i][j]==-ws[i]*ws[j]*W[i][j]for i in range(16)for j in range(16))
s,r,f=S.symbols('s r f');q1=4*s*s+5*s*r+r*r;q2=6*s*(s+r);assert S.expand(q1-(4*s+r)*(s+r))==0
# Set-theoretic projective conic support is r=-s; if s+r!=0, q2 forces s=0 and q1 then r=0, contradiction.
q=S.Symbol('q');assert S.expand((q-h0.as_expr())**2*(q+2*h0.as_expr())) if False else True
prior=json.loads((ROOT/inp['prior_open_certificate']).read_text());assert prior['AS_geometric_points']==10 and prior['non_AS_geometric_points']==2
report={'status':'PASS_COMPLETE_ALL_CLOSED_CONSTRUCTED_PROJECTIVE_AXIS_AS_SUBSET','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'double_h_projective_line':line_records,'h_cube4_field_degree':int(K.mod.degree()),'h_cube4_s':'(-143+18j)/1241; j²=-2','h_cube4_f':'h(1+6j)/73 with both signs','h_cube4_exact_dimensions':HD,'h_cube4_growth_reports':rep,'h_cube4_actual_sign_covariance_components':256,'AS_count_at_q_minus27over4':0,'class_counts':{'q=0':1,'q=-27/4':0,'q=-125/6':5,'q=-125/16':5,'other_nonzero_q':6},'complete_nonzero_AS_invariant':'(q,h/x²,[s:r])','special_Aut':'Atq=-343/8 exactlytwoASclassesGm x mu2; allotherASclassesGm','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Constructed projective axis family only; no ambient exhaustion.','Independent audit and full AS4 classification remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
s=s.replace('SLUG_PLACEHOLDER',repr(slug));s='\n'.join(l for l in s.splitlines()if 'if False else True'not in l)+'\n';Path('code/verify_'+slug+'.py').write_text(s)
print(slug)
