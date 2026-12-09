"""Uniform growth obstructions on the explicit line and first conic models.

Reconstruct all coordinates from the original primitive model. The original
six relation columns, all seventy-two Schur constraints and physical inverse
Pfaffian are checked. All coefficients and scales are regular on the explicit
base. This proves all-fiber lower bounds, not whole candidate coverage.
"""
import json,time
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_onezero_model import build_onezero_model,cross_kernel_atlas,ODD,HIGH
from exact_gaussian_rational_function import GaussianRationalFunctionField
from exact_multivariate_hilbert import hilbert
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic();D=build_model(True,'simple3_lambda3');root=build_onezero_model(D);atlas=cross_kernel_atlas(D);v=D['symbols'];r=root['r'];ell=s.Symbol('ell');u=s.Symbol('u');records=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_onezero_curves.json').read_text());reports=[]
for name,rec in records.items():
 F=GaussianRationalFunctionField(u);B=F.from_sympy(u*(u*u-1)*(u*u+1)).real;Z2=F.from_sympy(s.sympify(rec['scale_squared'],locals={'u':u}));maps={r:F.from_sympy(s.sympify(rec['r'],locals={'u':u})),ell:F.from_sympy(s.sympify(rec['ell'],locals={'u':u}))}
 def unit(poly):
  assert poly
  while poly.degree()>0:
   common=poly.gcd(B);assert common.degree()>0,('Nonunitfactor',name,str(poly));poly=poly//common
  return True
 def regular(co):return unit(co.den)
 assert not Z2.imag;unit(Z2.real);regular(Z2)
 for co in(maps[r],maps[r]-1,maps[ell]-maps[r]):
  assert not co.imag;unit(co.real);regular(co)
 cache={}
 def coefficient(co,oldfield):
  key=(oldfield,co)
  if key in cache:return cache[key]
  if oldfield in(s.QQ,s.QQ_I):value=F.from_sympy(oldfield.to_sympy(co))
  else:
   def polynomial(p):
    out=F.zero
    for mon,a in p.terms():
     term=F.from_sympy(oldfield.domain.to_sympy(a))
     for var,power in zip(oldfield.symbols,mon):
      if power:term*=maps[var]**power
     out+=term
    return out
   value=polynomial(co.numer)/polynomial(co.denom)
  cache[key]=value;return value
 free=atlas['finite']['free'];K=atlas['finite']['field'];A,*_=ring(free,K);alpha={s.Symbol(q):F.from_sympy(s.sympify(text,locals={'u':u}))for q,text in rec['odd_coordinates_over_scale'].items()if q in map(str,free)};assert set(alpha)==set(free);values={0:F.zero,1:F.one,6:maps[r]}
 for var,expr in atlas['finite']['images'].items():
  pp=A.from_expr(expr);value=F.zero
  for mon,co in pp.terms():
   assert sum(mon)==1;term=coefficient(co,K)
   for x,power in zip(free,mon):
    if power:term*=alpha[x]**power
   value+=term
  values[int(str(var)[1:])]=value
 def evaluate_odd(poly,parity):
  out=F.zero
  for mon,co in poly.terms():
   degree=sum(mon);assert degree%2==parity;term=coefficient(co,root['field'])*Z2**((degree-parity)//2)
   for idx,power in zip(ODD,mon):
    if power:term*=values[idx]**power
   out+=term
  return out
 for idx in HIGH:values[idx]=evaluate_odd(root['values'][idx],0)
 for pp in root['constraints']:
  if pp:assert not evaluate_odd(pp,max(map(sum,pp.monoms()))%2)
 assert not(Z2*evaluate_odd(root['P'],1)-F.one)
 # Evaluate original polynomials with their actual odd/high parities.
 RC,*_=ring(list(v),s.QQ_I)
 def evaluate_original(pp,parity):
  out=F.zero
  for mon,co in pp.terms():
   degree=sum(mon[idx]for idx in ODD);assert degree%2==parity;term=coefficient(co,s.QQ_I)*Z2**((degree-parity)//2)
   for idx,power in enumerate(mon):
    if power:term*=values[idx]**power
   out+=term
  return out
 RR=D['frame']*D['matrix'][:,:6];rows=[]
 for col in range(6):
  row=[]
  for word in range(16):
   count=int(word//4==3)+int(word%4==3);cp=int(col>=3);parity=(count+cp)%2;co=evaluate_original(RC.from_expr(s.expand(RR[word,col])),parity)*Z2**((parity-count-cp)//2);regular(co);row.append(co)
  rows.append(row)
 for co in values.values():regular(co)
 relations=[[(word//4,word%4,co)for word,co in enumerate(row)if co]for row in rows];last=4 if name=='line'else 6;dims,stages=hilbert(relations,F,last);assert dims[-1]==(37 if name=='line'else 88)
 print('ONEZERO_UNIFORM_CURVE_GROWTH_PASS',name,dims,flush=True);reports.append({'curve':name,'base':'u*(u²-1)*(u²+1)!=0','all_72_constraints_and_physical_inverse_Pfaffian':True,'all_original_relation_coefficients_and_scales_regular':True,'coordinates_over_odd_scale':{str(v[idx]):str(s.factor(F.to_sympy(value)))for idx,value in values.items()},'scale_squared':rec['scale_squared'],'original_six_relation_columns':[[str(F.to_sympy(co))for co in row]for row in rows],'generic_H_A':dims,'stages':stages,'uniform_conclusion':'EveryfiberontheexplicitbasehasH4>=37>35'if name=='line'else'EveryfiberontheexplicitbasehasH6>=88>84'})
report={'status':'PASS','scope':'Uniformall-fibergrowthobstructionsonspecifiedcanonicalonezeroline/conicmodels;allcandidatecoverageandotherchartsareseparate.','curves':reports,'method':'ExactQQ(i)(u)arithmetic,alloriginalrelationmaps/freecoordinateschecked;originalrelationcoefficientsregular;polynomialranksemicontinuitygivesallfiberlowerbound.','limitations':['Wholeonezerocandidatecoverintegration,wholelowopenindividualfiberregularityandglobalclassificationremainopen.','Independent audit pending;novelty unsearched;finite-threecount30/31.'],'elapsed_seconds':time.monotonic()-start};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_onezero_curve_growth_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:bothcanonicalonezerocurvesuniformlyexcludedbyoriginalrelationgrowth',flush=True)
