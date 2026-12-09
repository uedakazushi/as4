"""Whole-low-open one-active-column-axis candidate coverage, with all boundaries."""
import json
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
import verify_scalar_quarter_finite_three_simple_lambda3_axis010_cover as cover
import verify_scalar_quarter_finite_three_simple_lambda3_column_linear as column
import verify_scalar_quarter_finite_three_simple_lambda3_axis_linear as axis
from exact_polynomial_span import verify_polynomial_span
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];base=cover.base;R=base.R;rv=base.rv;u,r,t,aa,b,p,c,h,j=rv;Qcore=base.Q[:17];P=base.sub(base.data['Pnum']);L0=base.L[0];L1plus=2*r*h-(t-u)*p;L1minus=base.L[1];L2plus=base.L[2];L2minus=aa*(r+2*t-3*u)+4*(r-2*t-u)*h+4*(r+2*t-u)*j+4*(r-u)*c;checks=[]
for flag,degree,target,L1,L2 in [('000',7,aa*P,L1plus,L2plus),('001',7,aa*P,L1plus,L2minus),('011',8,P*L2plus,L1minus,L2minus)]:
 Q=Qcore+[L0,L1,L2];sources=[];labels=[]
 for idx,q in enumerate(Q):
  if not q:continue
  degrees={sum(m)for m in q.monoms()};assert len(degrees)==1;missing=degree-degrees.pop();od=max(sum(m[3:])for m in q.monoms())
  for odddegree in range(min(missing,4-od)+1):
   if(odddegree+od)%2!=0:continue
   for oo in combinations_with_replacement(range(3,9),odddegree):
    for ll in combinations_with_replacement(range(3),missing-odddegree):
     mult=ll+oo;pp=q
     for k in mult:pp*=rv[k]
     sources.append(pp);labels.append({'source':idx,'multiplier':list(mult)})
 rec=json.loads((ROOT/('certificates/scalar_quarter_finite_three_simple_lambda3_axis_flag'+flag+'_identity.json')).read_text());assert rec['source_labels']==labels and rec['factors']==['1'];assert verify_polynomial_span(sources,[target],rec['exact_certificate']);checks.append({'flag':flag,'degree':degree,'sources':len(sources),'target':'aP'if flag!='011'else'P*L2plus'});print('AXIS_FULL_FLAG_QQ_PASS',flag,flush=True)
# The A=0 boundary is the triple-column-zero locus. Here b!=0 follows from column.
rr,ss,bb,pp,cc=s.symbols('r s b p c');hh=cc-(rr-ss)*bb/2+1/bb;jj=-(rr-ss)*bb/2;su=dict(zip([q.as_expr()for q in rv],[s.Integer(1),rr,ss,s.Integer(0),bb,pp,cc,hh,jj]));polys=[]
for q in Qcore:
 num,den=s.cancel(q.as_expr().subs(su,simultaneous=True)).as_numer_denom();assert not(den.free_symbols-{bb});polys.append(s.Poly(num,rr,ss,bb,pp,cc,domain=s.QQ))
num,den=s.cancel(P.as_expr().subs(su,simultaneous=True)).as_numer_denom();assert not(den.free_symbols-{bb});PN=s.Poly(num,rr,ss,bb,pp,cc,domain=s.QQ)
def emit(q):
 terms=[]
 for mon,co in q.terms():
  term='('+str(co)+')'
  for var,e in zip(['r','s','b','p','c'],mon):
   if e:term+='*'+var+('^'+str(e)if e!=1 else '')
  terms.append(term)
 return '+'.join(terms)or '0'
items=[emit(q)for q in polys if q]+['z*r*s*b*(1-r+s)*('+emit(PN)+')-1'];script='ring R=0,(r,s,b,p,c,z),dp;ideal J='+','.join(items)+';ideal G=slimgb(J);if(reduce(poly(1),G)!=0){ERROR("Expectedunit");}ideal RED=reduce(J,G);for(int k=1;k<=ncols(RED);k++){if(RED[k]!=0){ERROR("Originalcolumns");}}print("LAMBDA3_ALL_COLUMN_ZERO_EXCLUDED");quit;';zero=replay(script,'all_column_zero_lowopen',subdir='finite_three_simple_lambda3_axis_cover',marker='LAMBDA3_ALL_COLUMN_ZERO_EXCLUDED',timeout=90)
report={'status':'PASS','scope':'Everylambda3lowproductnonzero,PSSnonzero,rank6candidatewithC=DzerohasAactiveandliesinflag010quadraticcover;alllowcoefficientsincluded.','QQ_flag_identities':checks,'all_column_zero_QQ_exclusion':zero,'uses_previously_proved_F_nonzero_on_lowopen':True,'forced_flag010':True,'all_coordinates_covered_by':'scalar_quarter_finite_three_simple_lambda3_axis010_cover_certificate.json','limitations':['OffaxisAC!=0onlowexceptioncurvesandlowproductzeroboundariesremainopen.','Individualfiberregularity/fullisoAut/globalclassificationopen;finite-threecompleted30/31.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_axis_cover_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:wholelowopensingle-columnaxisquadraticcandidatecoverwithallboundaries',flush=True)
