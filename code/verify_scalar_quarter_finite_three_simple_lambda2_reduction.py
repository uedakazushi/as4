"""Full necessary reduction,not a regularity proof for the remaining M_n curve."""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'simple3_lambda2');base=D['ring'];v=D['variables'];sv=D['symbols'];h=s.Symbol('h');local={str(x):x for x in(*sv,h)};reports=[]
def fmt(pp):
 if hasattr(pp,'ring'):return str(pp).replace('**','^')
 terms=[]
 for mon,co in s.Poly(pp,*sv,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
components=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda2_reduction_components.json').read_text())
def chart(name,su,unit=False,targets=(),component_key=None):
 subs={j:base.from_expr(s.sympify(co))for j,co in su.items()}
 def sub(pp):
  for j,co in subs.items():pp=pp.compose(v[j],co)
  return pp
 eq={}
 # The fifteen bordered Pfaffians are primitive rank constraints;no cached GB is an input.
 for pp in D['bordered_generators']:
  q=sub(pp)
  if q:q=q.monic();eq[tuple(q.terms())]=q
 pf=sub(D['pfaffian']);variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;ideal J='+','.join(fmt(pp)for pp in eq.values())+',h*('+fmt(pf)+')-1;ideal G=slimgb(J);'
 if unit:script+='if(reduce(poly(1),G)!=0){ERROR("Unit");}'
 else:
  script+='if(reduce(poly(1),G)!=1){ERROR("Proper");}'
  if component_key:
   for j,cc in enumerate(components[component_key]):
    pp=[s.sympify(q,locals=local)for q in cc];script+='ideal C'+str(j)+'='+','.join(fmt(q)for q in pp)+';'
   expr='C0'
   for j in range(1,len(components[component_key])):expr='intersect('+expr+',C'+str(j)+')'
   script+='ideal T=std('+expr+');'
  else:script+='ideal T='+','.join(fmt(s.sympify(pp))for pp in targets)+';'
  script+='int kk;int got;intvec POW;for(int j=1;j<=ncols(T);j++){got=0;for(kk=1;kk<=4;kk++){if(reduce(T[j]^kk,G)==0){got=kk;break;}}if(got==0){ERROR("Missing necessary power");}POW[j]=got;}print("NECESSARY_POWERS");POW;'
 # Independent direction:all other primitive constraints follow after SS localization.
 allgens=[sub(pp)for pp in D['generators']];script+='ideal ORIGINAL='+','.join(fmt(pp)for pp in allgens if pp)+';ideal RED=reduce(ORIGINAL,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Full Pfaffian");}}print("SIMPLE_LAMBDA2_REDUCTION_PASS");quit;'
 report=replay(script,name,subdir='finite_three_simple_lambda2_reduction',marker='SIMPLE_LAMBDA2_REDUCTION_PASS',timeout=55);report.update({'substitutions':{str(j):str(co)for j,co in su.items()},'unit':unit,'component_key':component_key,'power_bound':4});reports.append(report)
chart('main_v2zero',{0:1,2:0},True)
chart('main',{0:1,2:1},component_key='main')
n=sv[13];targets=[sv[j]for j in(1,2,6,9,10,12,14)]+[sv[4]-2*sv[5],sv[7]-2*n,sv[3]**2+2*sv[3]*n+2*n*n,sv[3]*sv[8]-2*sv[3]*n-4*sv[5]*n-4*n*n]
chart('low_v11one',{0:0,11:1},targets=targets)
chart('low_v2one',{0:0,11:0,12:0,2:1},True)
zero={0:0,11:0,12:0,2:0};chart('low_doublezero',zero|{5:0,3:-sv[7]/2},True)
off=[1,6,14,9,10]
for j,k in enumerate(off):chart('off'+str(k),zero|{5:1,**{q:0 for q in off[:j]},k:1},unit=k not in(1,6),component_key='off'+str(k)if k in(1,6)else None)
chart('single',zero|{5:1,**{q:0 for q in off}},component_key='single')
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda2_reduction_certificate.json').write_text(json.dumps({'status':'PRIMITIVE_PASS','scope':'Full candidate reduction;main M_n regularity still open','charts':reports},indent=2)+'\n');print('ALL_ELEVEN_PRIMITIVE_REDUCTIONS_PASS',flush=True)
from itertools import product
from exact_gaussian_univariate import GaussianUnivariateField
from exact_multivariate_hilbert import hilbert
A=s.Symbol('A');growth=[]
# Every matrix below is polynomial in its sole parameter over Q(i).
# Therefore a generic full relation-matrix rank is an upper bound in every fiber.
def exclude(label,vals,variable,degree,expected):
 C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.cancel);assert C[:6,:6].det()!=0;assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(D['frame']*C[:,:6]).applyfunc(s.cancel).applyfunc(s.expand);assert all(co.is_polynomial(A)for co in R);K=GaussianUnivariateField(A)if variable else s.QQ_I;rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,degree);assert dims[-1]==expected;assert expected>s.binomial(degree+3,3);growth.append({'case':label,'degree':degree,'all_admissible_fibers_dimension_at_least':expected,'coordinates':{str(j):str(co)for j,co in vals.items()},'stages':stages})
for rec in json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda2_bad_candidates.json').read_text()):
 vals={int(j):s.sympify(co,locals={'A':A,'I':s.I})for j,co in rec['coordinates'].items()};exclude(rec['name'],vals,rec['variable'],rec['degree'],rec['expected'])
# Exact coordinate action of the full finite component;the two main curves coincide as algebras.
n=s.Symbol('n');curves=[]
main_records=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda2_main_candidates.json').read_text())
for vals in main_records:
 su={var:s.sympify(vals.get(str(j),'0'),locals={'n':n})for j,var in enumerate(sv)};C=D['matrix'].subs(su).applyfunc(s.expand);assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);curves.append(C)
Z=D['frame'];rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda j,k:ZI[j,rows.index(k)]if k in rows else 0);J=s.eye(4);J[1,1]=J[2,2]=0;J[1,2]=J[2,1]=1;TJ=L*s.kronecker_product(J,J)*Z;assert Z*TJ==s.kronecker_product(J,J)*Z;assert(TJ*curves[0]*TJ.T+curves[1]).applyfunc(s.expand)==s.zeros(12)
t=s.Symbol('t',nonzero=True);B=s.diag(t*t,1,1,t);TB=L*s.kronecker_product(B,B)*Z;cv=[s.expand((TB*D['matrix']*TB.T)[j,k])for j,k in D['free_pairs']];assert cv[0]==t**4*sv[0] and cv[2]==t**5*sv[2]
assert s.cancel(D['pfaffian'].as_expr().subs({var:s.sympify(main_records[0].get(str(j),'0'),locals={'n':n})for j,var in enumerate(sv)})+(2*n-1)*(4*n-1)**2/4)==0
certificate={'status':'PASS','scope':'All AS targets in simple3_lambda2 reduce to the known W2 family or the single M_n curve,n!=1/4,1/2;M_n regularity still UNPROVED.','exact_primitive_replays':reports,'uniform_excluded_candidates':growth,'remaining_main_curve':main_records[0],'main_curve_other_component':'swap(b,c) changes the tensor by -1 and fixes n','conditional_isomorphism_and_Aut':'For AS members,parameters n are unique,Aut_gr=common Gm;v0!=0 separates M from W2.','limitations':['M_n existence/regularity at all values remains open.','Low-degree generic Hilbert agreement is not used as a regularity proof.','Independent audit,novelty search,andglobal classification remain open.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda2_reduction_certificate.json').write_text(json.dumps(certificate,indent=2,default=str)+'\n');print('PASS:full lambda2 AS candidate reduction to W2 or M_n,all other fibers excluded;M_n regularity OPEN')
