"""A linear tau carrier made from two actual small source numerators.
The quotient is lifted back exactly; no inverse of the carrier is used in R.
"""
from pathlib import Path
import json,importlib,time,resource
from flint import fmpq,fmpq_poly
resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2));m=importlib.import_module('8218_univariate_quotient_lift');units=importlib.import_module('8182_known_S21_polynomial_weight_units');start=time.monotonic();d=json.load(open('work/8427_actual_G11_row4144_numerators.json'));by={r['source']:r for r in d['records']};mass={r['source']:r['NN']for r in d['source_mass']};L=15*m.t-2;P=m.poly(by[1382]['N']);Q=m.poly(by[1441]['N']);A,rem=divmod(P,L);B,rem2=divmod(Q,L);assert not rem and not rem2
assert A==(20*m.k+43)and B==(254372*m.k+553297);det=fmpq(20*553297-43*254372);u=-fmpq(254372)/det;v=fmpq(20)/det;assert u*A+v*B==m.one and u*P+v*Q==L
virtual=dict(source=-1,word=4144,q='1',e=[0]*21,N=m.terms(L));base=m.solve(list(by.values())+[virtual]);assert base is not None,'bounded quotient lift did not produce a unit';U=m.poly(base['target_unit_N']);t0=fmpq(2,15);target=m.restrict(U,t0);candidates=[]
def finish(coefficients,label):
 weights={r['source']:m.poly(r['polynomial_weight'])for r in coefficients};cw=weights.pop(-1,m.zero);weights[1382]=weights.get(1382,m.zero)+cw*u;weights[1441]=weights.get(1441,m.zero)+cw*v;weights={key:q for key,q in weights.items()if q};assert sum((w*m.poly(by[key]['N'])for key,w in weights.items()),m.zero)==U
 coeff=[dict(source=key,q=by[key]['q'],e=by[key]['e'],actual_N=by[key]['N'],polynomial_weight=m.terms(w))for key,w in weights.items()];anchors=[]
 for r in coeff:
  ts=r['polynomial_weight']
  if len(ts)<=64 and max(a+b for a,b,n in ts)<=16 and units.decompose({(a,b):n for a,b,n in ts})is not None:anchors.append(r['source'])
 out=dict(word=4144,coefficients=coeff,target_unit_N=m.terms(U),target_known_S21_powers=base['target_known_S21_powers'],unit_anchor_source=min(anchors,key=lambda key:mass[key])if anchors else None,all_unit_anchor_sources=anchors,unknown_polynomial_inverse_used=False,polynomial_weight_terms=sum(len(r['polynomial_weight'])for r in coeff),max_weight_coefficient_characters=max(len(n)for r in coeff for a,b,n in r['polynomial_weight']),method=label,composite_carrier_sources=[1382,1441],virtual_carrier_source_not_materialized=True)
 candidates.append(out);print('COMPOSITE_CARRIER_UNIT',label,len(coeff),out['polynomial_weight_terms'],out['max_weight_coefficient_characters'],'anchors',anchors,flush=True)
finish(base['coefficients'],'two-source composite carrier and univariate extended gcd')
images=[(key,m.restrict(m.poly(r['N']),t0))for key,r in by.items()];images=[(key,F)for key,F in images if F]
for ordering in ['global_NN','quotient_degree','numerator_support']:
 order=sorted(images,key=lambda p:(mass[p[0]],p[1].degree(),len(by[p[0]]['N'])))if ordering=='global_NN'else sorted(images,key=lambda p:(p[1].degree(),mass[p[0]],len(by[p[0]]['N'])))if ordering=='quotient_degree'else sorted(images,key=lambda p:(len(by[p[0]]['N']),p[1].degree(),mass[p[0]]));basis={};answer=None
 def reduce(poly,coefs,sign):
  while poly and poly.degree()in basis:
   F,W=basis[poly.degree()];q=poly[poly.degree()];poly-=q*F
   for key,n in W.items():
    coefs[key]=coefs.get(key,fmpq(0))+sign*q*n
    if not coefs[key]:del coefs[key]
  return poly,coefs
 for key,F in order:
  if time.monotonic()-start>60:break
  rem,w=reduce(F,{key:fmpq(1)},-1)
  if rem:
   lead=rem[rem.degree()];basis[rem.degree()]=(rem/lead,{key:n/lead for key,n in w.items()})
  rem,weights=reduce(target,{},1)
  if not rem:answer=weights;break
 if answer is None:print('NO_CONSTANT_QUOTIENT_RELATION',ordering,len(basis),flush=True);continue
 weights={key:m.ctx.constant(w)for key,w in answer.items()};residual=U-sum((w*m.poly(by[key]['N'])for key,w in weights.items()),m.zero);cw,rem=divmod(residual,L);assert not rem;coeff=[dict(source=key,polynomial_weight=m.terms(w))for key,w in weights.items()]+[dict(source=-1,polynomial_weight=m.terms(cw))];finish(coeff,'cost-ordered constant quotient relation '+ordering)
Path('work/8428_actual_composite_linear_carrier_unit_candidates.json').write_text(json.dumps(dict(status='EXACT_FULL_QQ_COMPOSITE_CARRIER_UNITS_REQUIRE_INDEPENDENT_INTEGER_AND_ACTUAL_R_SCALAR_CHECKS',input_raw_sha256=d['input_raw_sha256'],composite_carrier_N=m.terms(L),carrier_Bezout=dict(u=str(u),v=str(v)),quotient_tau=str(t0),candidates=candidates,seconds=time.monotonic()-start,matrix_operation_applied=False),indent=2)+'\n')
