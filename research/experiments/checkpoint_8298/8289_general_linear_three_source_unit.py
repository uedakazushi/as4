from pathlib import Path
from flint import fmpq_poly,fmpq
import json,importlib,time
m=importlib.import_module('8218_univariate_quotient_lift');data=json.load(open('work/8285_primitive_linear_rows_large_numerators.json'));start=time.monotonic()
def qnumerator(p,A,B):
 d=max((b for a,b in p.to_dict()),default=0);F=fmpq_poly([])
 for(a,b),c in p.to_dict().items():F+=fmpq_poly([0]*a+[c])*(-B)**b*A**(d-b)
 return F,d
result=[]
for w in [65584,16846849,285282304]:
 by={r['source']:r for r in data['records']if r['word']==w};Nc=m.poly(by[178]['N']);dd=Nc.to_dict();A=fmpq_poly([dd.get((a,1),0)for a in range(3)]);B=fmpq_poly([dd.get((a,0),0)for a in range(3)]);assert A.gcd(B).degree()==0
 F,d=qnumerator(m.poly(by[1419]['N']),A,B);G,e=qnumerator(m.poly(by[1464]['N']),A,B);g,a,b=F.xgcd(G);assert g.degree()==0 and g[0]==1
 weights={1419:m.embed(a*A**d),1464:m.embed(b*A**e)};residual=m.one-sum((q*m.poly(by[s]['N'])for s,q in weights.items()),m.zero);c,rem=divmod(residual,Nc);assert not rem;weights[178]=c
 coeff=[dict(source=s,q=by[s]['q'],e=by[s]['e'],actual_N=by[s]['N'],polynomial_weight=m.terms(p))for s,p in weights.items()]
 assert sum((m.poly(r['polynomial_weight'])*m.poly(r['actual_N'])for r in coeff),m.zero)==m.one
 count=sum(len(r['polynomial_weight'])for r in coeff);digits=max(len(v)for r in coeff for x,y,v in r['polynomial_weight']);print('ACTUAL_GENERAL_LINEAR_THREE_SOURCE_UNIT',w,count,digits,flush=True)
 result.append(dict(word=w,carrier=178,coefficients=coeff,target_unit_N=[[0,0,'1']],target_known_S21_powers=[0]*21,unit_anchor_source=None,all_unit_anchor_sources=[],unknown_polynomial_inverse_used=False,polynomial_weight_terms=count,max_weight_coefficient_characters=digits))
Path('work/8289_general_linear_three_source_units.json').write_text(json.dumps(dict(status='POSITIVE_EXACT_GENERAL_LINEAR_QUOTIENT_UNITS_INDEPENDENT_SYMPY_PENDING',input_raw_sha256=data['input_raw_sha256'],candidates=result,seconds=time.monotonic()-start),indent=2)+'\n')
