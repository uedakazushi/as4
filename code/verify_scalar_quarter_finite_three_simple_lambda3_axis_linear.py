"""Exact QQ linear condition on a whole one-column axis of the lambda3 locus."""
import json
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from sympy.polys.rings import ring
import verify_scalar_quarter_finite_three_simple_lambda3_grassmann_reduction as base
from scalar_quarter_finite_three_simple_lambda3_relative import derive
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];data=derive(base.D,base.Q);v=base.D['symbols'];a=s.Symbol('a');R,*rv=ring([v[0],v[1],v[6],a,v[2],v[3],v[5],v[9],v[10],v[13]],s.QQ);coords=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_monomial_S3.json').read_text());axis={v[7]:-v[2],v[8]:2*v[10],v[4]:2*v[5]+a};loc=dict(zip(map(str,v),v));images=[R.from_expr(s.expand(s.sympify(p,locals=loc).subs(axis,simultaneous=True)))for p in coords['new_coordinates']]
def sub(p):
 out=R.zero
 for mon,c in p.terms():
  term=R(c)
  for q,e in zip(images,mon):
   if e:term*=q**e
  out+=term
 return out
Q=list(map(sub,data['constraints']));P=sub(data['Pnum']);E=rv[3]+4*rv[6]+4*rv[8]+4*rv[9]-4*rv[7];target=P*E;sources=[];labels=[]
for j,p in enumerate(Q):
 if not p:continue
 degrees={sum(m)for m in p.monoms()};assert len(degrees)==1;total=degrees.pop();maxodd=max(sum(m[3:])for m in p.monoms());parity=maxodd%2;missing=7-total
 for od in range(min(missing,4-maxodd)+1):
  if(od+parity)%2:continue
  for oo in combinations_with_replacement(range(3,10),od):
   for ll in combinations_with_replacement(range(3),missing-od):
    mult=ll+oo;pp=p
    for k in mult:pp*=rv[k]
    sources.append(pp);labels.append({'constraint':j,'multiplier':list(mult)})
rec=json.loads((ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_axis_linear_identity.json').read_text());assert labels==rec['source_labels'];assert verify_polynomial_span(sources,[target],rec['exact_certificate']);rr,ss,aa,bb,pp,cc,hh,jj=rv[1],rv[2],rv[3],rv[4],rv[5],rv[6],rv[8],rv[9]
axisE=lambda p:p.compose(rv[0],R.one).compose(rv[7],hh+jj+cc+aa/4)
pairs=[(aa+2*(rr-ss)*bb+4*jj,-aa+2*(rr+ss)*bb-4*hh-4*cc),(2*rr*hh-(ss-1)*pp,aa*rr+2*rr*jj+2*rr*cc-(ss+1)*pp),(aa*(rr-2*ss+3)+4*(rr+1)*(hh+jj)+4*(rr-2*ss+1)*cc,aa*(rr+2*ss-3)+4*(rr-2*ss-1)*hh+4*(rr+2*ss-1)*jj+4*(rr-1)*cc)]
for index,scale,(left,right)in zip((0,4,8),(R.one,R(4),R(-1)/4),pairs):assert axisE(Q[index])==scale*left*right
report={'status':'PASS','scope':'Alllambda3rank-six/PSSnonzerocandidateswithv0*v1*v6!=0,v2+v7=0,v8-2v10=0satisfy4v10+4v13+v4+2v5-4v9=0. NoAactiveassumptionneeded.','source_count':len(sources),'identity_degree':7,'identity':'Pnum*E=sumQQ*Schur_Q5_source*monomial afterC=Dzero','full_QQ_identity_verified':True,'eight_linear_flags_cover_verified':True,'factor_pairs':[[str(p)for p in row]for row in pairs],'limitations':['Doesnotproveatmostonecolumnsumisactive.','Lowzeroboundaries/fullparameterclassification/fullisoAutremainopen;finite-threecount30/31.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_axis_linear_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:wholelowopenone-columnaxislinearequationbyexactQQdegree7identity',flush=True)
