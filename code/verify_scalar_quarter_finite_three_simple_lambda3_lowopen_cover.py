"""All low-product-open lambda3 rank-six candidates lie on the explicit surface."""
import json
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy.polys.rings import ring
import verify_scalar_quarter_finite_three_simple_lambda3_axis_cover as axis
import verify_scalar_quarter_finite_three_simple_lambda3_column_product as cubic
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];data=axis.base.data;oldx=data['symbols'];keep=[j for j in range(12)if j!=7];R,*rv=ring([oldx[j]for j in keep],s.QQ)
def Dzero(q):
 out={}
 for mon,co in q.terms():
  m=list(mon);co*=(-1)**m[7];m[5]+=m[7];del m[7];key=tuple(m);out[key]=out.get(key,R.domain.zero)+co
 return R.from_dict(out)
Q=[Dzero(q)for q in data['constraints']];P=Dzero(data['Pnum']);O=list(map(Dzero,data['O']));assert O[0]==0;action=next(a for a in data['actions']if tuple(a['permutation'])==(0,2,1));maps=[];signs=[]
for old in keep:
 j=action['maps'][old];sgn=action['signs'][old]
 if j==7:j=5;sgn=-sgn
 maps.append(keep.index(j));signs.append(sgn)
def actmon(m):
 mm=[0]*11;sgn=1
 for j,e in enumerate(m):mm[maps[j]]+=e;sgn*=signs[j]**e
 return tuple(mm),sgn
def act(q):return R.from_dict({actmon(m)[0]:co*actmon(m)[1]for m,co in q.terms()})
assert act(P)==-P
@lru_cache(maxsize=100000)
def canonical(m,epsilon):
 mm,sgn=actmon(m)
 if m<mm:return m,1
 if mm<m:return mm,epsilon*sgn
 return m,1+epsilon*sgn
def compressed(q,epsilon):
 out={}
 for m,co in q.terms():
  mm,w=canonical(m,epsilon)
  if w:out[mm]=out.get(mm,R.domain.zero)+co*w
 return R.from_dict(out)
def projection(q,epsilon):return q+epsilon*act(q)
def monomial(indices):
 q=R.one
 for j in indices:q*=rv[j]
 return q
def replay_identity(rec,constraints,targets,epsilon):
 labels=rec['source_labels']
 def raw(lab):return constraints[lab['constraint']]*monomial(lab['multiplier'])
 sources=[compressed(raw(lab),epsilon).quo_ground(R.domain.convert(s.Rational(lab['scale'])))for lab in labels];ct=[compressed(q,epsilon).quo_ground(R.domain(2))for q in targets];cert=rec['exact_certificate'];assert verify_polynomial_span(sources,ct,cert)
 for target,identity in zip(targets,cert['identities']):
  answer=R.zero
  for item in identity:
   lab=labels[item['source']];answer+=R.domain.convert(s.Rational(item['coefficient']))*projection(raw(lab),epsilon).quo_ground(R.domain.convert(s.Rational(lab['scale'])))
  assert answer==target
 return len(sources)
loc={str(q):q for q in oldx};newL=[];linear_checks=[]
for epsilon,name in[(-1,'minus'),(1,'plus')]:
 rec=json.loads((ROOT/('certificates/scalar_quarter_finite_three_simple_lambda3_Dzero_linear_'+name+'_identity.json')).read_text());L=[R.from_expr(s.sympify(q,locals=loc))for q in rec['candidates']];assert all(act(q)==-epsilon*q for q in L);count=replay_identity(rec,Q,[P*q for q in L],epsilon);newL+=L;linear_checks.append({'epsilon':epsilon,'identities':len(L),'sources':count});print('DZERO_SIX_LINEAR_FULL_QQ_PASS',epsilon,len(L),flush=True)
# Express the previously proved one-column bilinear equation in the same ring.
coords=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_monomial_S3.json').read_text());V={j:Dzero(data['ring'].from_expr(s.sympify(q,locals=loc)))for j,q in zip(coords['free_original_indices'],coords['old_free_coordinates'])};L2=V[0]*(V[4]-2*V[5]-V[8]+2*V[10]+4*V[13])+2*(V[1]-V[6])*V[2];assert act(L2)==L2
constraints=Q+[L2]+newL;target=P*O[1]*O[2];assert act(target)==-target;rec=json.loads((ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_Dzero_pairproduct_identity.json').read_text());assert rec['status']=='QQfullidentityPASS';count=replay_identity(rec,constraints,[target],-1);print('DZERO_PAIRPRODUCT_FULL_QQ_PASS',flush=True)
report={'status':'PASS','scope':'Alllambda3rank6/PSSnonzerocandidateswithv0*v1*v6!=0areS3equivalenttotheexplicitquadratic-coversurface;alllowcoefficientboundariesincluded.','six_linear_full_QQ_identities':linear_checks,'pairproduct_identity_sources':count,'pairproduct_identity':'OnDzero,Pnum*Ob*Oc=sumQQReynolds(J,Q5,knownL2,sixnewL3)*monomials','full_QQ_lifts_verified':True,'column_products_forced_zero':['Oa*Ob','Oa*Oc','Ob*Oc'],'exactly_one_column_sum_nonzero':True,'parameter_cover':'scalar_quarter_finite_three_simple_lambda3_axis010_cover_certificate.json','uses_whole_axis_cover_and_all_S3_actions':True,'limitations':['Lowproductzeroone/allzeroandallindividualfiberregularity/fullisoAutremainopen.','Finite-threecompletedcount30/31;globalclassification/audit/noveltyopen.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_lowopen_cover_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:wholelowproductopenlambda3quadraticcandidatecoverwithallparameterboundaries',flush=True)
