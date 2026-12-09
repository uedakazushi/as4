"""All lambda111 candidates lie in two explicit charts;not full classification."""
import json
from pathlib import Path
from itertools import permutations,combinations
import sympy as s
from scalar_quarter_finite_three_model import build_model
from exact_polynomial_span import verify_polynomial_span
from scalar_quarter_finite_three_simple_lambda3_grassmann import coordinate_data,chart
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'simple3_lambda3');v=D['symbols'];R=D['ring'];Q=[];identity_reports=[]
for name in('odd_quadratics','even_quadratics'):
 rec=json.loads((ROOT/'certificates/finite_three_simple_lambda3_saturation'/(name+'.json')).read_text());qq=[R.from_expr(s.sympify(q,locals={str(x):x for x in v}))for q in rec['quadratic_polynomials']];sources=[D['generators'][a['generator']]*D['variables'][a['multiplier']]for a in rec['source_labels']];assert verify_polynomial_span(sources,[q*D['pfaffian']for q in qq],rec);Q+=qq;identity_reports.append({'certificate':name,'exact_identities':len(qq)})
rec,B,M=coordinate_data(D);assert B+B.T==s.zeros(5)
for j in range(5):
 a,b,c,d=[a for a in range(5)if a!=j];pf=s.expand(B[a,b]*B[c,d]-B[a,c]*B[b,d]+B[a,d]*B[b,c]);assert s.expand(pf-s.sympify(rec['Pfaffian_ratios'][j])*Q[j].as_expr())==0
assert s.Matrix.vstack(*[s.hessian(q.as_expr(),v)for q in Q]).rank()==10
Z=D['frame'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();left=s.Matrix(12,16,lambda j,k:ZI[j,rr.index(k)]if k in rr else 0);bb=s.symbols('b:10');yy=s.symbols('y:5');V=M.inv()*s.Matrix([*bb,*yy]);oddorbit=[];evenorbit=[];actions=[]
for perm in permutations(range(3)):
 A=s.zeros(4);A[3,3]=1
 for j,k in enumerate(perm):A[k,j]=1
 T=left*s.kronecker_product(A,A)*Z;assert Z*T==s.kronecker_product(A,A)*Z;CN=T*D['matrix']*T.T;cv=s.Matrix([s.expand(CN[j,k])for j,k in D['free_pairs']]);new=(M*cv).subs(dict(zip(v,V)),simultaneous=True).applyfunc(s.expand);assert all(not(q.free_symbols&set(yy))for q in new[:10]);assert new[0]in(bb[0],-bb[0]);assert all(not(new[j].free_symbols&{bb[0],bb[7],bb[8],bb[9]})for j in range(1,7));oddorbit.append([s.diff(new[1],bb[j])for j in range(1,7)]);evenorbit.append([s.diff(new[7],bb[j])for j in range(7,10)]);actions.append({'permutation':perm,'B_upper':list(map(str,new[:10]))})
assert s.Matrix(oddorbit).rank()==6 and s.Matrix(evenorbit).rank()==3
charts={}
for case in('F_nonzero','odd','even','zero'):
 data=chart(D,case);BV=s.zeros(5)
 for value,(j,k)in zip(data['B_upper'],combinations(range(5),2)):BV[j,k]=value;BV[k,j]=-value
 for j in range(5):
  a,b,c,d=[a for a in range(5)if a!=j];assert s.expand(BV[a,b]*BV[c,d]-BV[a,c]*BV[b,d]+BV[a,d]*BV[b,c])==0
 charts[case]=data
assert charts['zero']['P']==0;data=charts['even'];polys=[p for p in data['bordered']if p];items=[str(p).replace('**','^')for p in polys]+['h*('+str(data['P']).replace('**','^')+')-1'];script='ring r=0,('+','.join(map(str,data['variables']))+'),dp;ideal J='+','.join(items)+';ideal G=slimgb(J);if(reduce(poly(1),G)!=0){ERROR("Unit expected");}ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("LAMBDA3_EVEN_BOUNDARY_PASS");quit;';unit=replay(script,'even_only_B_boundary',subdir='finite_three_simple_lambda3_grassmann',marker='LAMBDA3_EVEN_BOUNDARY_PASS',timeout=90)
report={'status':'PASS','scope':'All lambda111 rank-six topswithPfSS!=0 lie inF_nonzero orodd Grassmann charts,with11/10freecoordinates. No regularity or full classification claim.','five_exact_QQ_saturation_identities':identity_reports,'Grassmann_coordinate_determinant':str(M.det()),'Pfaffian_ratios':rec['Pfaffian_ratios'],'S3_actions':actions,'odd_orbit_rank':6,'even_quotient_orbit_rank':3,'zero_B_PfSS_identically_zero':True,'even_only_QQ_unit':unit,'remaining_charts':{case:{'B_upper':list(map(str,charts[case]['B_upper'])),'V':list(map(str,charts[case]['V']))}for case in('F_nonzero','odd')},'limitations':['Both remainingcharts needcandidateclassification/regularity/exclusion/fullisoAut.','Globalclassification,independentaudit,andnoveltysearchremainopen.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_grassmann_reduction_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:fiveQQsaturationidentities,exactGrassmannstructure,allS3coverage,twochartedreductionandQQboundaryexclusion',flush=True)
