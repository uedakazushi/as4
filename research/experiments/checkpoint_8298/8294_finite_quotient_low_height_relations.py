"""Exact constant-weight relations modulo primitive linear Nc and source1419.
Any answer is lifted to a full QQ[k,tau] identity before being reported positive.
"""
from pathlib import Path
import importlib,json,time,resource
from flint import fmpq_poly,fmpq
resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2));m=importlib.import_module('8218_univariate_quotient_lift');data=json.load(open('work/8285_primitive_linear_rows_large_numerators.json'));mass={r['source']:r['NN']for r in data['source_mass']};start=time.monotonic();w=16846849;by={r['source']:r for r in data['records']if r['word']==w};Nc=m.poly(by[178]['N']);d=Nc.to_dict();A=fmpq_poly([d.get((i,1),0)for i in range(3)]);B=fmpq_poly([d.get((i,0),0)for i in range(3)])
def qnumerator(p):
 degree=max((b for a,b in p.to_dict()),default=0);F=fmpq_poly([])
 for(a,b),c in p.to_dict().items():F+=fmpq_poly([0]*a+[c])*(-B)**b*A**(degree-b)
 return F,degree
F1,d1=qnumerator(m.poly(by[1419]['N']));g,iv,z=A.xgcd(F1);assert g==fmpq_poly([1]);basis={};inputs={};reason=None;answer=None

def guard(p,weights):
 if time.monotonic()-start>90:raise RuntimeError('90sec exact finite quotient search cap')
 if any(len(str(v))>4000 for v in weights.values()):raise RuntimeError('4000char intermediate coefficient cap')
def reduce(p,weights,sign):
 while p and p.degree()in basis:
  Q,W=basis[p.degree()];c=p[p.degree()];p-=c*Q
  for key,value in W.items():
   weights[key]=weights.get(key,fmpq(0))+sign*c*value
   if not weights[key]:del weights[key]
  guard(p,weights)
 return p,weights
try:
 for key in sorted(by,key=lambda k:(mass[k],k)):
  if key in [178,1419]:continue
  Fi,di=qnumerator(m.poly(by[key]['N']));inputs[key]=(Fi,di)
  if not Fi:continue
  poweriv=fmpq_poly([1]);baseiv=iv;exponent=di
  while exponent:
   if exponent&1:poweriv=(poweriv*baseiv)%F1
   baseiv=(baseiv*baseiv)%F1;exponent>>=1
  p=(Fi*poweriv)%F1;p,weights=reduce(p,{key:fmpq(1)},-1)
  if p:
   c=p[p.degree()];p/=c;weights={key:v/c for key,v in weights.items()};basis[p.degree()]=(p,weights)
  rem,weights=reduce(fmpq_poly([1]),{},+1)
  print('FINITE_QUOTIENT_BASIS',key,len(basis),'targetremainder',rem.degree(),flush=True)
  if not rem:answer=weights;break
except (RuntimeError,TypeError)as e:reason=str(e)
candidates=[]
if answer:
 power=max(inputs[key][1]for key in answer);C=A**power
 for key,value in answer.items():F,degree=inputs[key];C-=value*F*A**(power-degree)
 Q,rem=divmod(C,F1);assert not rem
 # AH=1 mod Nc; uA+vB=1 holds over QQ[k].
 g,u,v=A.xgcd(B);assert g==fmpq_poly([1]);H=m.embed(u)-m.embed(v)*m.t
 shift=max(0,power-d1);Qpoly=m.embed(Q)*H**shift if power>=d1 else m.embed(Q*A**(d1-power))
 weights={key:m.ctx.constant(value)for key,value in answer.items()};weights[1419]=Qpoly
 residual=m.one-sum((P*m.poly(by[key]['N'])for key,P in weights.items()),m.zero);carrier,rem=divmod(residual,Nc);assert not rem;weights[178]=carrier
 assert sum((P*m.poly(by[key]['N'])for key,P in weights.items()),m.zero)==m.one
 coeff=[dict(source=key,q=by[key]['q'],e=by[key]['e'],actual_N=by[key]['N'],polynomial_weight=m.terms(P))for key,P in weights.items()if P]
 candidates=[dict(word=w,coefficients=coeff,target_unit_N=[[0,0,'1']],target_known_S21_powers=[0]*21,unit_anchor_source=min(answer,key=lambda key:mass[key]),all_unit_anchor_sources=list(answer),unknown_polynomial_inverse_used=False)]
 print('FINITE_QUOTIENT_UNIT_LIFT',len(coeff),sum(len(r['polynomial_weight'])for r in coeff),max(len(v)for r in coeff for a,b,v in r['polynomial_weight']),flush=True)
Path('work/8294_low_height_general_linear_units.json').write_text(json.dumps(dict(status='EXACT_FINITE_QUOTIENT_SEARCH_POSITIVE_LIFTS_REQUIRE_INDEPENDENT_CHECK',input_raw_sha256=data['input_raw_sha256'],candidates=candidates,basis_rank=len(basis),stop_reason=reason,seconds=time.monotonic()-start),indent=2)+'\n')
