"""Cost-ordered exact QQ relations in a linear-component quotient.

Constant or low-degree univariate weights may be far cheaper than two-source
Bezout weights. Every result is lifted to the full bivariate polynomial ring.
"""
from pathlib import Path
import json,time,importlib,sys
from flint import fmpq_poly,fmpq
m=importlib.import_module('8218_univariate_quotient_lift')
unit=importlib.import_module('8182_known_S21_polynomial_weight_units')
fresh=json.load(open('work/8228_all_sources_linear_row_numerators.json'))
records=fresh['records'];assert all(r['source']!=193 and r['word']==4294971424 for r in records)
mass={a['source']:a['NN']for a in fresh['source_mass']};by={r['source']:r for r in records}
carrier=by[1464];Nc=m.poly(carrier['N']);assert Nc==3*m.t-4
t0=fmpq(4,3);U=(m.k+2)*(2*m.k+1);G=m.restrict(U,t0)
inputs=[]
for r in records:
 F=m.restrict(m.poly(r['N']),t0)
 if F:inputs.append((r['source'],F))
inputs.sort(key=lambda z:(mass[z[0]],z[1].degree(),len(by[z[0]]['N']),z[0]))
all_divisible=all(not divmod(F,G)[1]for key,F in inputs)
if all_divisible:inputs=[(key,F//G)for key,F in inputs];target=fmpq_poly([1])
else:target=G
basis={};start=time.monotonic();updates=0
def check(p,w):
 if time.monotonic()-start>60:raise RuntimeError('bounded 60sec quotient relation search')
 if len(w)>600 or p.degree()>96:raise RuntimeError('bounded support/degree')
 if any(len(str(q))>2600 for q in w.values()):raise RuntimeError('bounded coefficient height')
def reduce(p,w,sign):
 # sign=-1 tracks p as the input combination; sign=+1 accumulates target expansion.
 while p:
  d=p.degree()
  if d not in basis:break
  B,W=basis[d];q=p[d];p-=q*B
  for key,v in W.items():
   w[key]=w.get(key,fmpq(0))+sign*q*v
   if not w[key]:del w[key]
  check(p,w)
 return p,w
answer=None;reason=None;max_shift=None
try:
 for d in range(4):
  for key,F in inputs:
   shifted=fmpq_poly([0]*d+[1])*F;p,w=reduce(shifted,{(key,d):fmpq(1)},-1)
   if p:
    lead=p[p.degree()];p=p/lead;w={x:q/lead for x,q in w.items()};basis[p.degree()]=(p,w)
   rem,coefs=reduce(target,{},+1)
   updates+=1
   if not rem:answer=coefs;max_shift=d;break
  if answer is not None:break
except RuntimeError as e:reason=str(e)
candidates=[]
if answer is not None:
 weights={}
 for(key,d),q in answer.items():weights[key]=weights.get(key,m.zero)+m.ctx.from_dict({(d,0):q})
 diff=U-sum((w*m.poly(by[key]['N'])for key,w in weights.items()),m.zero)
 cw,rem=divmod(diff,Nc);assert not rem
 if cw:weights[1464]=weights.get(1464,m.zero)+cw
 assert sum((w*m.poly(by[key]['N'])for key,w in weights.items()),m.zero)==U
 coefficients=[dict(source=key,q=by[key]['q'],e=by[key]['e'],actual_N=by[key]['N'],polynomial_weight=m.terms(w))for key,w in weights.items()if w]
 anchors=[]
 for a in coefficients:
  ts=a['polynomial_weight']
  if len(ts)<=64 and max(i+j for i,j,q in ts)<=16 and unit.decompose({(i,j):q for i,j,q in ts})is not None:anchors.append(a['source'])
 powers=[0]*21;powers[17]=powers[18]=1
 candidates.append(dict(word=4294971424,coefficients=coefficients,target_unit_N=m.terms(U),target_known_S21_powers=powers,unit_anchor_source=min(anchors,key=lambda j:mass[j])if anchors else None,all_unit_anchor_sources=anchors,weight_degree_in_quotient=max_shift,unknown_polynomial_inverse_used=False))
result=dict(status='EXACT_LOW_DEGREE_QUOTIENT_RELATION_REQUIRES_INDEPENDENT_ACTUAL_BINDING',input_raw_sha256=fresh['input_raw_sha256'],candidates=candidates,quotient_tau=str(t0),actual_carrier=1464,available_nonzero_quotient_sources=len(inputs),quotient_basis_rank=len(basis),all_quotients_exactly_divisible_by_known_G=all_divisible,basis_insertions_and_target_checks=updates,stop_reason=reason,seconds=time.monotonic()-start)
Path('work/8229_actual_low_degree_quotient_candidates.json').write_text(json.dumps(result,indent=2)+'\n')
print('LOW_DEGREE_QUOTIENT_RELATION_RESULT',len(candidates),'rank',len(basis),'seconds',result['seconds'],flush=True)
for C in candidates:print('sources',len(C['coefficients']),'weight_terms',sum(len(a['polynomial_weight'])for a in C['coefficients']),'anchors',C['all_unit_anchor_sources'],'quotient_degree',C['weight_degree_in_quotient'],flush=True)
