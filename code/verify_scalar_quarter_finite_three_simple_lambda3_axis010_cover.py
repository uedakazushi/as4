"""Whole low-open active-axis flag010 parameter coverage, including r=-1."""
import json
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
import verify_scalar_quarter_finite_three_simple_lambda3_axis010_scale as base
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];R=base.R;rv=base.rv;u,r,t,aa,b,p,c,h,j=rv;B=2*t*(r-t)*(r+u)*b-4*t*u*u*c-aa*u*u*(r+t);sources=[];labels=[]
for idx,q in enumerate(base.Q):
 if not q:continue
 degree={sum(m)for m in q.monoms()};assert len(degree)==1;missing=6-degree.pop();od=max(sum(m[3:])for m in q.monoms())
 for odddegree in range(min(missing,2-od)+1):
  if(odddegree+od)%2!=0:continue
  for oo in combinations_with_replacement(range(3,9),odddegree):
   for ll in combinations_with_replacement(range(3),missing-odddegree):
    mult=ll+oo;pp=q
    for k in mult:pp*=rv[k]
    sources.append(pp);labels.append({'source':idx,'multiplier':list(mult)})
rec=json.loads((ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_axis010_Blinear_identity.json').read_text());assert rec['source_labels']==labels and rec['factors']==['v1'];assert verify_polynomial_span(sources,[r*aa*B],rec['exact_certificate']);rr,ss,A,bb=s.symbols('r s a b');d=rr-ss;e=d-1;cc=d*(rr+1)*bb/2-A*(rr+ss)/(4*ss);jj=-A/4-d*bb/2;hh=cc+A/2-d*bb/2+1/bb;pp=s.cancel(rr*(A+2*jj+2*cc)/(ss+1));su=dict(zip([q.as_expr()for q in rv],[s.Integer(1),rr,ss,A,bb,pp,cc,hh,jj]));qb=2*ss*d*d*bb*bb-A*d*bb+2*ss;line2=s.cancel(base.L[2].as_expr().subs(su,simultaneous=True));assert s.cancel(line2-2*(rr+1)*qb/(bb*ss))==0;j1=s.cancel(base.Q[1].as_expr().subs(su,simultaneous=True).subs(rr,-1));assert s.cancel(j1+2*A*qb.subs(rr,-1)/(bb*ss*(ss+1)))==0;scale=A*A*d*(ss+1)+8*ss*ss*e*e;TT=e*(4*ss*d*bb/A-1);assert s.cancel(A*A*(TT*TT-(rr*rr-ss*ss+1))-(8*ss*e*e*qb-2*scale))==0
# The c/a formula agrees with the previously constructed quadratic cover.
Z=((rr+1)*TT-rr*rr-rr*ss+2*rr+2*ss*ss+ss-1)/(8*ss*e);assert s.cancel(cc/A-Z)==0;assert s.cancel(bb/A-(TT+rr-ss-1)/(4*ss*d*e))==0
report={'status':'PASS','scope':'Everylambda3lowproductnonzero,C=Dzero,Aactive,flag010candidatehasexplicitquadratic-covercoordinates;alllowcoefficientsincludingr=-1covered.','scale_equation':'a^2=-8*s^2*(r-s-1)^2/((r-s)*(s+1))','T':'(r-s-1)*(4*s*(r-s)*b/a-1)','T_square':'r^2-s^2+1','b_over_a':'(T+r-s-1)/(4*s*(r-s)*(r-s-1))','c_over_a':'((r+1)*T-r^2-r*s+2*r+2*s^2+s-1)/(8*s*(r-s-1))','remaining_coordinates':'j=-a/4-(r-s)*b/2;h=c+a/2-(r-s)*b/2+1/b;p=r*(a+2*j+2*c)/(s+1);v9=h+j+c+a/4;highuniqueSchur','B_QQ_identity_verified':True,'quadratic_b_relation_all_r_including_minus_one_verified':True,'T_square_polynomial_identity_verified':True,'limitations':['Necessityanduniquecoordinatesforthisflagonly;otherthreeaxisflags/Azero/offaxislowexceptioncurves/lowzeroboundariesremainopen.','Regularityofallparticularfibers/fullisoAut/globalclassificationnotproved;30/31finite-threecomplete.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_axis010_cover_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:wholelowopenactiveaxisflag010quadraticcoverincludingr=-1',flush=True)
