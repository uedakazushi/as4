"""All-closed formIII exclusion under EIGHT EXPLICIT PLANE HYPOTHESES.

Fresh full cyclic kernel and original Pfaffians, four QQ polynomial ideal
identities, a global involution, and pinned proved growth/special-value results.
This does not assert the eight planes are necessary in the original AS locus.
"""
from pathlib import Path
import sys,json,gzip,hashlib,time,re
import sympy as s
from flint import fmpq,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'));SLUG='scalar_quarter_two_point_balanced_nondeg_form_III_eight_plane_complete';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['uniform_certificate','uniform_proof','growth_certificate','growth_input','growth_proof','special_certificate','special_proof','witness_bundle','native_helper','kernel_helper']:
 assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
assert json.loads((ROOT/literal['growth_certificate']).read_text())['status']=='PASS_ENTIRE_RATIONAL_FAMILY_NONAS'
assert json.loads((ROOT/literal['special_certificate']).read_text())['status']=='PASS_ENTIRE_LAMBDA_PM1_AS_LOCUS_EMPTY'
with gzip.open(ROOT/literal['witness_bundle'],'rt')as st:witness=json.load(st)
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
ell=s.Symbol('ell',real=True);x,y,u,w=s.symbols('x y u w',real=True);d=json.loads((ROOT/literal['uniform_certificate']).read_text());rec=next(r for r in d['charts']if r['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={'x':x,'y':y,'u':u,'w':w}).subs({x:1,y:ell,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);a,b,c,dd=Y;quadrics=[a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+ell*a*c];fresh=reconstruct_unit_kernel(quadrics,(ell,),());assert fresh['uniform_constraint_rank']==54 and fresh['kernel'].cols==12;assert(fresh['kernel']*N[fresh['free_rows'],:]-N).applyfunc(s.expand)==s.zeros(66,12);assert N[rec['compact_free_rows'],:]==s.eye(12)
print('FRESH_ORIGINAL_FORMIII_ALL792_KERNEL_IDENTITIES_PASS',time.monotonic()-start,flush=True)
nn=native_pfaffians(N,(ell,),());ctx=nn['context'];g=ctx.gens();P=nn['SS'];zero=ctx.constant(0);vp=[s.Matrix([s.sympify(v,locals={'ell':ell})for v in witness[k]])for k in ['first_candidate','second_candidate']];growth=json.loads((ROOT/literal['growth_input']).read_text());assert all(s.cancel(a-s.sympify(b,locals={'q':ell}))==0 for a,b in zip(vp[0],growth['v']))
frame=fresh['frame'];J=s.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]]);G=s.diag(1,1/ell,ell**2,ell)*J;GG=s.kronecker_product(G,G);assert G*G==ell*s.eye(4);rows=list(frame.subs(ell,2).T.rref()[1]);M=(frame.extract(rows,range(12)).inv()*(GG*frame).extract(rows,range(12))).applyfunc(s.cancel);assert(frame*M-GG*frame).applyfunc(s.cancel)==s.zeros(16,12);assert M[:6,6:]==s.zeros(6)and M[6:,:6]==s.zeros(6)and s.factor(M[:6,:6].det())==ell**6
for v in M:
 den=s.fraction(s.cancel(v))[1];assert len(s.Poly(den,ell).terms())==1
CC=[]
for v in vp:
 C=s.zeros(12)
 for co,(i,j)in zip(N*v,PAIRS):C[i,j]=s.cancel(co);C[j,i]=-C[i,j]
 CC.append(C)
assert(M*CC[0]*M.T+ell**2*CC[1]).applyfunc(s.cancel)==s.zeros(12)
def parameter(expr):return ctx.from_dict({(0,)*12+(m[0],):fmpq(str(c))for m,c in s.Poly(s.cancel(expr),ell,domain=s.QQ).terms()})
for j,v in enumerate(vp):
 sub=[parameter(ell**4*p)for p in v]+[g[-1]];assert all(not p.compose(*sub)for ix,p in nn['sources']);expected=(-1 if j==0 else 1)*g[-1]**10*(g[-1]-1)**4*(g[-1]+1)/2;assert P.compose(*sub)==expected
slopes=[s.cancel((vp[1][i]-vp[0][i])/(-ell))for i in range(10)];assert vp[0][10]==vp[1][10]==1 and vp[0][11]==0 and vp[1][11]==-ell
subs=[parameter(ell**4*vp[0][i])*g[10]+parameter(ell**4*slopes[i])*g[11]for i in range(10)]+[g[10]*g[-1]**4,g[11]*g[-1]**4,g[-1]];subs[0]+=g[0]*g[-1]**4;subs[6]+=g[6]*g[-1]**4
# Normalize only by units of QQ[ell,1/(ell*(ell^2-1))].
def normalized(p,monic=True):
 assert p;k=int(p.term_content().monoms()[0][-1]);p=p//g[-1]**k
 for f in [g[-1]-1,g[-1]+1]:
  while p.total_degree()>0:
   q,r=divmod(p,f)
   if r:break
   p=q
 return p/p.leading_coefficient()if monic else p
polys=[];seen=set()
for ix,p in nn['sources']:
 q=p.compose(*subs)
 if not q:continue
 q=normalized(q)
 if str(q)not in seen:seen.add(str(q));polys.append(q)
PP=normalized(P.compose(*subs),False);assert len(polys)==476 and [str(p)for p in polys]==witness['normalized_original_source_polynomials']and str(PP)==witness['normalized_original_P']
def parse(text):return fmpq_mpoly(re.sub(r'\bzz\b','v2',re.sub(r'\bhh\b','v1',text)),ctx)
assert all(all(m[1]==m[2]==0 for m in p.monoms())for p in polys+[PP]);count=0
for record in witness['closed_identities']:
 chart=record['chart'];assert chart in ['v10_one','v10_zero'];sources=polys+[g[1]*PP-1,g[10]-1 if chart=='v10_one'else g[10],g[2]*g[-1]*(g[-1]-1)*(g[-1]+1)-1];targets=[g[0],g[6],g[11]*(g[11]+g[-1]*g[10])]if chart=='v10_one'else[ctx.constant(1)];assert record['source_count']==len(sources)and record['target_polynomials']==[str(p)for p in targets]
 for ident in record['identities']:
  j=ident['target'];answer=sum((parse(r['coefficient'])*sources[r['source']]for r in ident['weights']),zero);assert answer==targets[j];count+=1
 assert len(record['identities'])==len(targets)
assert count==4
report={'status':'PASS_FORMIII_ALL_CLOSED_EIGHT_PLANE_CONDITIONAL_RECOGNITION_AND_AS_EMPTY','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_cyclic_constraint_rank':54,'original_full_kernel_identities':792,'original_Pfaffians_rebuilt':495,'normalized_original_eight_plane_sources':476,'full_QQ_ideal_identities':4,'source_coefficient_entries':sum(len(i['weights'])for r in witness['closed_identities']for i in r['identities']),'all_closed_on_ell_ell2minus1_unit_open':True,'v10_zero_chart_excluded':True,'v10_one_extra_coordinates_forced':[0,6],'binary_top_equation':'v11*(v11+ell*v10)=0','geometric_candidates_per_sign_on_unit_open':2,'candidate_involution':'diag(1,ell^-1,ell^2,ell)*J','involution_square':'ell*I','full_original_tensor_congruence_verified':True,'all_candidate_model_Pfaffians_verified':True,'all_candidate_models_NON_AS_by_proved_uniform_growth_and_involution':True,'ell_plus_minus_one_AS_empty_by_proved_dependency':True,'plane_hypotheses_required':8,'eight_planes_necessary_in_original_AS_locus_proved':False,'all_original_formIII_parameters_classified':False,'AS_classes_under_eight_plane_hypotheses_all_ell_nonzero':0,'global_AS4_classification_complete':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
