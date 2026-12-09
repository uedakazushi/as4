"""Whole-low-coefficient scale equation and denominator exclusion on flag010."""
import json
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from sympy.polys.rings import ring
import verify_scalar_quarter_finite_three_simple_lambda3_grassmann_reduction as base
from scalar_quarter_finite_three_simple_lambda3_relative import derive
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];data=derive(base.D,base.Q);v=base.D['symbols'];a=s.Symbol('a');R,u,r,t,aa,b,p,c,h,j=ring([v[0],v[1],v[6],a,v[2],v[3],v[5],v[10],v[13]],s.QQ);rv=R.gens;loc=dict(zip(map(str,v),v));coords=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_monomial_S3.json').read_text());su={v[7]:-v[2],v[8]:2*v[10],v[4]:2*v[5]+a,v[9]:v[10]+v[13]+v[5]+a/4};images=[R.from_expr(s.expand(s.sympify(q,locals=loc).subs(su,simultaneous=True)))for q in coords['new_coordinates']]
def sub(q):
 out=R.zero
 for mon,co in q.terms():
  term=R(co)
  for im,e in zip(images,mon):
   if e:term*=im**e
  out+=term
 return out
Q=list(map(sub,data['constraints']));L=[aa*u+2*(r-t)*b+4*u*j,aa*r+2*r*j+2*r*c-(t+u)*p,aa*(r-2*t+3*u)+4*(r+u)*(h+j)+4*(r-2*t+u)*c];Q+=L;scale=aa*aa*(r-t)*(t+u)+8*t*t*(r-t-u)**2;target=u*r*aa*scale;sources=[];labels=[]
for idx,q in enumerate(Q):
 if not q:continue
 degrees={sum(m)for m in q.monoms()};assert len(degrees)==1;missing=7-degrees.pop();od=max(sum(m[3:])for m in q.monoms())
 for odddegree in range(min(missing,3-od)+1):
  if(odddegree+od)%2!=1:continue
  for oo in combinations_with_replacement(range(3,9),odddegree):
   for ll in combinations_with_replacement(range(3),missing-odddegree):
    mult=ll+oo;pp=q
    for k in mult:pp*=rv[k]
    sources.append(pp);labels.append({'source':idx,'multiplier':list(mult)})
rec=json.loads((ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_axis010_scale_identity.json').read_text());assert labels==rec['source_labels'];assert rec['factors']==['v0*v1'];assert verify_polynomial_span(sources,[target],rec['exact_certificate']);assert scale.compose(r,t)==8*t*t*u*u;assert scale.compose(t,-u)==8*u*u*r*r;assert scale.compose(r,t+u)==aa*aa*u*(t+u)
report={'status':'PASS','scope':'AxisC=D=Ezero,flag010,lowproduct!=0,A!=0,alllowcoefficientsincluded','scale_equation':'A^2*(v1-v6)*(v6+v0)+8*v6^2*(v1-v6-v0)^2=0','identity_degree':7,'source_count':len(sources),'full_QQ_identity_verified':True,'forced_nonzero':['v1-v6','v6+v0','v1-v6-v0'],'limitations':['Onlyflag010scaleequation;allothercoordinates/fullaxisflags/generalregularity/allisoAutopen.','Finite-threecompleted30/31;globalclassificationopen.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_axis010_scale_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:flag010wholelowQQscaleidentityandthreeforcednonzerodenominators',flush=True)
