"""Short exact integral relations in the six-dimensional quotient.
LLL selects candidates; every surviving unit is lifted and checked over QQ[k,tau].
"""
from pathlib import Path
exec(Path('work/8313_quadratic_carrier_number_field_units.py').read_text().split('candidates=[]')[0])
from flint import fmpz_mat,fmpq
from fractions import Fraction
from math import lcm,gcd,isqrt
units=importlib.import_module('8182_known_S21_polynomial_weight_units');fresh=json.load(open('work/8330_current_quadratic_row_numerators.json'));word=17592186175744;by={r['source']:r for r in fresh['records']if r['word']==word};mass={r['source']:r['NN']for r in fresh['source_mass']};F1=fieldpoly(by[1419]['N']);assert F1.degree()==3;vectors=[];images={}
for key in sorted(by,key=lambda key:(mass[key],key)):
 if key in [178,1419]:continue
 F=fieldpoly(by[key]['N']);image=F.rem(F1)
 if image.is_zero:continue
 v=[Fraction(0)for _ in range(6)]
 for (b,),value in image.rep.to_dict().items():
  for a,c in enumerate(reversed(value.to_list())):v[2*int(b)+a]=Fraction(str(c))
 vectors.append((key,v));images[key]=F
 if len(vectors)>=24:break
assert len(vectors)==24;trials=[];relations=[]
for number in [8,16,24]:
 rows=[];tags=[]
 for key,v in vectors[:number]:
  rows.append(v);tags.append((key,0));rows.append([z for i in range(3)for z in [-v[2*i+1],v[2*i]-v[2*i+1]]]);tags.append((key,1))
 den=lcm(*(q.denominator for v in rows for q in v));integers=[[q.numerator*(den//q.denominator)for q in v]for v in rows];digits=max(len(str(abs(q)))for v in integers for q in v);scale=10**(5*digits+40);weights=[max(1,isqrt(max(1,mass[key]//max(1,mass[vectors[0][0]]))))for key,a in tags];n=len(rows)
 lattice=fmpz_mat(n,n+5,[value for i,row in enumerate(integers)for value in [scale*q for q in row[1:]]+[weights[i]if j==i else 0 for j in range(n)]])
 reduced=lattice.lll();found=0
 for i in range(n):
  if any(reduced[i,j]for j in range(5)):continue
  ns=[]
  for j,w in enumerate(weights):assert int(reduced[i,j+5])%w==0;ns.append(int(reduced[i,j+5])//w)
  assert all(sum(ns[j]*integers[j][a]for j in range(n))==0 for a in range(1,6));constant=sum(ns[j]*integers[j][0]for j in range(n))
  if not constant:continue
  g=0
  for v in ns:g=gcd(g,v)
  ns=[v//g for v in ns];constant//=g
  if constant<0:ns=[-v for v in ns];constant=-constant
  coefficients={}
  for (key,a),v in zip(tags,ns):
   if v:coefficients[key]=coefficients.get(key,m.zero)+m.ctx.from_dict({(a,0):fmpq(v*den,constant)})
  assert sum((fieldpoly(m.terms(weight))*images[key]for key,weight in coefficients.items()),S.Poly(0,t,domain=K)).rem(F1)==S.Poly(1,t,domain=K)
  support=sum(mass[key]for key in coefficients);height=max(len(str(abs(v)))for v in ns);relations.append(dict(number=number,coefficients=coefficients,height=height,support_mass=support,constant=str(fmpq(constant,den)),integer_coefficients=ns,tags=tags));found+=1
 trials.append(dict(source_count=number,lattice_rows=n,nonconstant_coordinate_count=5,max_input_integer_digits=digits,scale_digits=5*digits+41,positive_exact_constant_relations=found));print('EXACT_LLL_UNIT_RELATIONS',number,found,flush=True)
# Compare low-height and low-support alternatives; no test of costs is inferred from LLL.
chosen=[];seen=set()
for rows in [sorted(relations,key=lambda r:(r['height'],r['support_mass'])),sorted(relations,key=lambda r:(r['support_mass'],r['height']))]:
 for row in rows:
  token=tuple((key,str(value))for key,value in sorted(row['coefficients'].items()))
  if token in seen:continue
  seen.add(token);chosen.append(row)
  if len(chosen)in [3,6]:break
candidates=[]
for index,row in enumerate(chosen[:6]):
 coefficients=dict(row['coefficients']);remainder=S.Poly(1,t,domain=K)
 for key,weight in coefficients.items():remainder-=fieldpoly(m.terms(weight))*images[key]
 Q=remainder.exquo(F1);coefficients[1419]=lift(Q);residual=m.one-sum((weight*m.poly(by[key]['N'])for key,weight in coefficients.items()),m.zero);C,rem=divmod(residual,m.k*m.k+m.k+1);assert not rem;coefficients[178]=C
 assert sum((weight*m.poly(by[key]['N'])for key,weight in coefficients.items()),m.zero)==m.one
 coeff=[dict(source=key,q=by[key]['q'],e=by[key]['e'],actual_N=by[key]['N'],polynomial_weight=m.terms(weight))for key,weight in coefficients.items()if weight]
 anchors=[]
 for r in coeff:
  ts=r['polynomial_weight']
  if len(ts)<=64 and max(a+b for a,b,c in ts)<=16 and units.decompose({(a,b):v for a,b,v in ts})is not None:anchors.append(r['source'])
 count=sum(len(r['polynomial_weight'])for r in coeff);height=max(len(c)for r in coeff for a,b,c in r['polynomial_weight']);print('FULL_QQ_LLL_UNIT',index,len(coeff),count,height,'anchors',anchors,flush=True)
 candidates.append(dict(word=word,coefficients=coeff,target_unit_N=[[0,0,'1']],target_known_S21_powers=[0]*21,unit_anchor_source=min(anchors,key=lambda key:mass[key])if anchors else None,all_unit_anchor_sources=anchors,unknown_polynomial_inverse_used=False,polynomial_weight_terms=count,max_weight_coefficient_characters=height,LLL_input_sources=row['number'],LLL_integer_coefficient_max_digits=row['height'],support_source_mass=row['support_mass']))
Path('work/8352_LLL_quadratic_unit_candidates.json').write_text(json.dumps(dict(status='EXACT_LLL_SELECTED_UNIT_IDENTITIES_FULL_QQ_CHECKED_INDEPENDENT_INTEGER_AND_ACTUAL_COST_PENDING',input_raw_sha256=fresh['input_raw_sha256'],word=word,trials=trials,candidates=candidates,seconds=time.monotonic()-start,matrix_operation_applied=False),indent=2)+'\n')
