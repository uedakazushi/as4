"""Bounded exact Macaulay search. Require a monomial coefficient as unit anchor."""
from pathlib import Path
from flint import fmpq
import json,collections,time,sys
base={};exec(Path('work/8020_find_QQ_known_unit_polynomial_combinations.py').read_text().split('units=targets();data=')[0],base)
import importlib
unit_weights=importlib.import_module('8182_known_S21_polynomial_weight_units')
units=base['targets']();order=base['order'];clean=base['clean']
if len(sys.argv)>4:
 supplied=json.load(open(sys.argv[4]));units=[]
 for target in supplied['targets']:
  powers=target['powers'];assert len(powers)==21 and all(isinstance(e,int)and 0<=e<=8 for e in powers)
  poly=base['S'].Poly(base['S'].prod(f**e for f,e in zip(base['SF'],powers)),base['k'],base['t'],domain='ZZ')
  terms={(a,b):fmpq(int(n))for(a,b),n in poly.terms()}
  units.append(dict(terms=terms,powers=powers,label=str(poly.as_expr())))
data=json.load(open(sys.argv[1]));degree=int(sys.argv[3])if len(sys.argv)>3 else 1
assert 0<=degree<=4
shifts=[(a,d-a)for d in range(degree+1)for a in range(d+1)]
mass=json.load(open(sys.argv[5])) if len(sys.argv)>5 else None
if mass is not None:
 assert mass['input_raw_sha256']==data['input_raw_sha256'] and mass['status'].startswith('PASS_')
 costs={r['source']:r['NN'] for r in mass['source_mass']}
else:costs={}
rows=collections.defaultdict(list)
for r in data['records']:rows[r['word']].append(r)
start=time.monotonic();out=[];scanned=0;timed_out=False
def eliminate(v,basis,weights,sign):
 while v:
  p=max(v,key=order)
  if p not in basis:return False
  a=v[p];bv,bc=basis[p]
  for ex,c in bv.items():
   z=v.get(ex,fmpq(0))-a*c
   if z:v[ex]=z
   else:v.pop(ex,None)
  for j,c in bc.items():
   z=weights.get(j,fmpq(0))+sign*a*c
   if z:weights[j]=z
   else:weights.pop(j,None)
 return True
for word,rs in sorted(rows.items(),key=lambda item:sum(len(r['N'])for r in item[1])):
 if time.monotonic()-start>75:timed_out=True;break
 rs.sort(key=lambda r:(costs.get(r['source'],0),len(r['N']),max(a+b for a,b,n in r['N']),r['source']))
 basis={};found=False;row_start=time.monotonic()
 for index,row in enumerate(rs):
  if time.monotonic()-start>75 or time.monotonic()-row_start>12:timed_out=True;break
  for sa,sb in shifts:
   v={(a+sa,b+sb):fmpq(n)for a,b,n in row['N']};co={(index,sa,sb):fmpq(1)}
   if not eliminate(v,basis,co,-1):
    p=max(v,key=order);a=v[p];basis[p]=({ex:c/a for ex,c in v.items()},{j:c/a for j,c in co.items()})
  possible=[]
  for U in units:
   v=U['terms'].copy();weights={}
   if not eliminate(v,basis,weights,1):continue
   coeff=collections.defaultdict(dict)
   for(j,a,b),q in weights.items():coeff[j][(a,b)]=q
   anchors=[j for j,p in coeff.items()if unit_weights.decompose(p)is not None]
   # A zero auxiliary source can supply coefficient one even when these coefficients are all nonunits.
   # Rebuild every polynomial identity from original, unchanged numerator data.
   total={}
   for j,p in coeff.items():
    for(sa,sb),q in p.items():
     for a,b,n in rs[j]['N']:total[(a+sa,b+sb)]=total.get((a+sa,b+sb),fmpq(0))+q*fmpq(n)
   assert clean(total)==U['terms']
   possible.append((coeff,U,anchors))
  if possible:
   coeff,U,anchors=min(possible,key=lambda x:(sum(costs.get(rs[j]['source'],0)for j in x[0]),len(x[0]),sum(len(p)for p in x[0].values()),sum(x[1]['powers'])))
   anchor=min(anchors,key=lambda j:rs[j]['source'])if anchors else None
   out.append(dict(word=word,source_count=len(coeff),coefficient_degree_bound=degree,target_unit_polynomial=U['label'],target_unit_N=[[a,b,str(q)]for(a,b),q in U['terms'].items()],target_known_S21_powers=U['powers'],unit_anchor_source=rs[anchor]['source']if anchor is not None else None,requires_zero_auxiliary_source=anchor is None,unit_anchor_factorization=(unit_weights.decompose(coeff[anchor])if anchor is not None else None),coefficients=[dict(source=rs[j]['source'],polynomial_weight=[[a,b,str(q)]for(a,b),q in p.items()],q=rs[j]['q'],e=rs[j]['e'],actual_N=rs[j]['N'])for j,p in coeff.items()]))
   found=True;break
 scanned+=1
out.sort(key=lambda c:(sum(costs.get(x['source'],0)for x in c['coefficients']),c['source_count'],sum(len(x['polynomial_weight'])for x in c['coefficients']),sum(len(x['actual_N'])for x in c['coefficients'])))
result=dict(status='EXACT_POLYNOMIAL_WEIGHT_KNOWN_UNIT_CANDIDATES_ONLY',input_raw_sha256=data['input_raw_sha256'],coefficient_degree_bound=degree,approved_target_count=len(units),rows_available=len(rows),rows_processed=scanned,time_guard_reached=timed_out,candidates=out,source_support_histogram=dict(collections.Counter(x['source_count']for x in out)),seconds=time.monotonic()-start,matrix_operation_applied=False,source_mass_input=(sys.argv[5]if mass else None),source_cost_ordering=bool(mass),unknown_polynomial_inverse_used=False,anchor_restriction='all 21 declared S21 polynomial factors recognized by exact division; zero auxiliary if this candidate has no recognized unit coefficient',full_S21_coefficient_anchor_recognition=True)
Path(sys.argv[2]).write_text(json.dumps(result,indent=2)+'\n')
print('POLYNOMIAL_WEIGHT_UNIT_CANDIDATES',len(out),result['source_support_histogram'],result['seconds'],flush=True)
