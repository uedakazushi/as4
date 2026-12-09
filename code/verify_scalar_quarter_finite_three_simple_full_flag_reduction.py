"""Exact P-saturation identities and a complete one-chart atlas;not regularity."""
import json
from pathlib import Path
from itertools import permutations
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'simple3_flag_full');R=D['ring'];v=D['variables'];sv=D['symbols'];P=D['pfaffian'];folder=ROOT/'certificates/finite_three_simple_full_flag_saturation';Q=[None]*5;identity_reports=[]
for name in('first_d2','first_d3'):
 c=json.loads((folder/(name+'.json')).read_text());qq=[R.from_expr(s.sympify(pp,locals={str(x):x for x in sv}))for pp in c['quadratic_polynomials']]
 for j,p in zip(c['quadratic_indices'],qq):Q[j]=p
 sources=[D['generators'][row['generator']]*v[row['multiplier']]for row in c['source_labels']];assert verify_polynomial_span(sources,[P*p for p in qq],c);identity_reports.append({'certificate':name,'exact_identities':len(qq)})
assert all(q is not None for q in Q);c=json.loads((folder/'second.json').read_text());assert list(map(str,Q))==c['quadratic_candidates'];sources=[]
for row in c['source_labels']:
 p=D['generators'][row['generator']]if row['kind']=='Pfaffian'else Q[row['generator']]
 for j in row['multiplier']:p*=v[j]
 sources.append(p)
F=v[0]-v[1]+v[6];assert verify_polynomial_span(sources,[F*F*P],c);print('EXACT_TWO_STAGE_PFAFFIAN_HYPERPLANE_PASS',flush=True)
# Symmetric-group action and the full off-weight orbit.
Z=D['frame'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();L=s.Matrix(12,16,lambda j,k:ZI[j,rr.index(k)]if k in rr else 0);orbit=[];actions=[]
for perm in permutations(range(3)):
 A=s.zeros(4);A[3,3]=1
 for j,k in enumerate(perm):A[k,j]=1
 T=L*s.kronecker_product(A,A)*Z;assert Z*T==s.kronecker_product(A,A)*Z;CN=T*D['matrix']*T.T;cv=[s.expand(CN[j,k])for j,k in D['free_pairs']];assert all(cv[j]in[sv[k]*eps for k in(0,1,6)for eps in(1,-1)]for j in(0,1,6));assert s.expand(cv[0]-cv[1]+cv[6])in(sv[0]-sv[1]+sv[6],-sv[0]+sv[1]-sv[6]);orbit.append([s.diff(cv[2],x)for x in sv]);actions.append({'permutation':perm,'low':[str(cv[j])for j in(0,1,6)],'v2':str(cv[2])})
assert s.Matrix(orbit).rref()[1]==(2,3,5,7,8,10)
off=(2,3,5,7,8,10,4,9,11,13,12,14);zero={v[j]:R.zero for j in(0,1,6,2,3,5,7,8,10)};pp=P
for var,value in zero.items():pp=pp.compose(var,value)
assert pp==0
reports=[]
def chart(name,su):
 substitutions={j:R.from_expr(s.sympify(co))for j,co in su.items()}
 def sub(p):
  for j,co in substitutions.items():p=p.compose(v[j],co)
  return p
 polys={}
 for p in D['generators']:
  p=sub(p)
  if p:p=p.monic();polys[tuple(p.terms())]=p
 pf=sub(P);items=[str(p).replace('**','^')for p in polys.values()]+['h*('+str(pf).replace('**','^')+')-1'];variables=[str(x)for j,x in enumerate(sv)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;ideal J='+','.join(items)+';ideal G=slimgb(J);if(reduce(poly(1),G)!=0){ERROR("Unit expected");}ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("SIMPLE_FULL_ATLAS_EXACT_PASS");quit;';r=replay(script,name,subdir='finite_three_simple_full_flag_atlas',marker='SIMPLE_FULL_ATLAS_EXACT_PASS',timeout=30);r['substitutions']={str(j):str(co)for j,co in su.items()};reports.append(r)
chart('lowzero_v2one',{0:0,1:0,6:0,2:1})
for j,k in enumerate(off):
 if j>=2:chart('off'+str(k),{0:1,**{a:0 for a in off[:j]},k:1})
# Invertible low block and constant linear elimination ranks.
X=[0,1,2,6,7,9];Y=[3,4,8,10,11];A=D['matrix'].extract(X,X);assert s.factor(A.det())==sv[0]**2*sv[1]**2*sv[6]**2/4;middle=(4,9,11,13);high=(12,14);CY=D['matrix'].extract(Y,Y);MY=s.Matrix([[s.diff(CY[j,k],sv[a])for a in middle]for j in range(5)for k in range(j+1,5)]);ME=s.Matrix([[s.diff(D['matrix'][j,5],sv[a])for a in high]for j in Y]);assert MY.rank()==4 and ME.rank()==2
assert CY.subs({sv[j]:0 for j in middle})==s.zeros(5)
assert D['matrix'].extract(X,[5]).subs({sv[j]:0 for j in middle})==s.zeros(6,1)
assert D['matrix'].extract(X,Y).subs({sv[j]:0 for j in(2,3,5,7,8,10)})==s.zeros(6,5)
swapAB=next(a for a in actions if tuple(a['permutation'])==(1,0,2));assert swapAB['v2']=='-v2 - v3'
report={'status':'PASS','scope':'All simple3_flag_full rank-six tops with PfSS!=0 normalize to v0=v2=1,v1=v6+1;lowproduct-zero tops can choose v6=0. No regularity or full classification claim.','exact_saturation':'P*Q_j in primitivePfideal forfiveQ;F²*P in(Pf,Q);henceF²*P² inprimitiveideal andF0 at every allowedpoint.','identities':identity_reports+[{'certificate':'second','exact_identities':1}],'S3_actions':actions,'unit_charts':reports,'low_block_determinant':'v0²*v1²*v6²/4','middle_high_linear_ranks':[4,2],'remaining_cases':['v6*(v6+1)!=0:filtered Schur eliminates six coordinates','v6=0:separate boundary'],'limitations':['Both remaining charts/candidates need regularity or exclusion.','Global classification,independentaudit,andnovelty remain open.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_full_flag_reduction_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:universal F0 byexactQQidentities;completefullflagonechartatlas;11primitiveQQunits;filteredranks')
