"""Exact QQ bilinear condition with just one column sum zero; no axis hypothesis."""
import json
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from sympy.polys.rings import ring
import verify_scalar_quarter_finite_three_simple_lambda3_grassmann_reduction as base
from scalar_quarter_finite_three_simple_lambda3_relative import derive
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];data=derive(base.D,base.Q);v=base.D['symbols'];odd=[2,3,4,5,8,9,10,13];R,*rv=ring([v[0],v[1],v[6]]+[v[j]for j in odd],s.QQ);coords=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_monomial_S3.json').read_text());loc=dict(zip(map(str,v),v));images=[R.from_expr(s.expand(s.sympify(q,locals=loc).subs(v[7],-v[2])))for q in coords['new_coordinates']]
def sub(p):
 out=R.zero
 for mon,c in p.terms():
  term=R(c)
  for q,e in zip(images,mon):
   if e:term*=q**e
  out+=term
 return out
Q=list(map(sub,data['constraints']));P=sub(data['Pnum']);L=rv[0]*(rv[5]-2*rv[6]-rv[7]+2*rv[9]+4*rv[10])+2*(rv[1]-rv[2])*rv[3];sources=[];labels=[]
for j,p in enumerate(Q):
 if not p:continue
 degrees={sum(m)for m in p.monoms()};assert len(degrees)==1;missing=8-degrees.pop();maxodd=max(sum(m[3:])for m in p.monoms());parity=maxodd%2
 for od in range(min(missing,4-maxodd)+1):
  if(od+parity)%2:continue
  for oo in combinations_with_replacement(range(3,11),od):
   for ll in combinations_with_replacement(range(3),missing-od):
    mult=ll+oo;pp=p
    for k in mult:pp*=rv[k]
    sources.append(pp);labels.append({'constraint':j,'multiplier':list(mult)})
rec=json.loads((ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_column_linear_identity.json').read_text());assert labels==rec['source_labels'];assert verify_polynomial_span(sources,[P*L/4],rec['exact_certificate']);rr,ss,b,p,aa,c,cc,k,h,j=rv[1:];A=aa-2*c;C=cc-2*h;jsol=-(A-C)/4-(rr-ss)*b/2;reduced=Q[3].compose(rv[0],R.one).compose(j,jsol);B=-A+C+(rr-ss)*b-2*c+2*h;assert reduced==-4*rr*ss*(b*B-2)
report={'status':'PASS','scope':'Allrank6/PSSnonzerolambda3candidateswithlowproduct!=0andD=v2+v7=0;C/Aarbitrary.','condition':'v0*(v4-2*v5-v8+2*v10+4*v13)+2*(v1-v6)*v2=0','identity_degree':8,'source_count':len(sources),'full_QQ_identity_verified':True,'after_v0_one':'b*(-A+C+(r-s)*b-2*c+2*h)=2','v2_nonzero_on_whole_chart':True,'axis_flags_first_plus_forced_without_new_denominators':True,'limitations':['DoesnotproveA*Czero.','Lowproductzeroboundaries/generalregularity/allisoAut/globalcoverageopen;30/31finite-threecomplete.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_column_linear_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:wholeDzerochartQQbilinearidentityandv2nonzero',flush=True)
