"""Two-source univariate Bezout identities; lift unit-image coefficients too.

An S21-unit in the quotient has an explicit global S21-unit lift. Replacing a
coefficient by that lift changes the residual by the carrier polynomial only.
"""
from pathlib import Path
from itertools import combinations
import json,importlib,time
from flint import fmpq
m=importlib.import_module('8218_univariate_quotient_lift');units=importlib.import_module('8182_known_S21_polynomial_weight_units')
data=json.load(open('work/8228_all_sources_linear_row_numerators.json'));by={a['source']:a for a in data['records']};mass={a['source']:a['NN']for a in data['source_mass']};changed={1336,1296,427,1646}
carrier=1464;Nc=m.poly(by[carrier]['N']);assert Nc==3*m.t-4;t0=fmpq(4,3);U=(m.k+2)*(2*m.k+1);G=m.restrict(U,t0);images=[m.restrict(f,t0)for f in m.SF]
def unit_lift(p):
 if not p:return None
 rest=p;es=[0]*21
 for i,f in enumerate(images):
  if f.degree()<=0:continue
  while rest.degree()>=f.degree():
   q,r=divmod(rest,f)
   if r:break
   rest=q;es[i]+=1
 if rest.degree()!=0:return None
 out=m.ctx.constant(rest[0])
 for f,e in zip(m.SF,es):out*=f**e
 assert m.restrict(out,t0)==p
 return out,es
selected={}
for j,a in by.items():
 if j in changed or j==carrier or mass[j]>80000:continue
 F=m.restrict(m.poly(a['N']),t0)
 if not F:continue
 P,R=divmod(F,G);assert not R
 if P.degree()>6:continue
 lead=P[P.degree()];monic=P/lead;token=tuple(str(c)for c in monic)
 record=(j,monic,lead)
 if token not in selected or(mass[j],len(a['N']),j)<(mass[selected[token][0]],len(by[selected[token][0]]['N']),selected[token][0]):selected[token]=record
found=[];seen=set();start=time.monotonic()
for (i,P,pi),(j,Q,qj) in combinations(selected.values(),2):
 gcd,a,b=P.xgcd(Q)
 if gcd.degree()!=0:continue
 a=a/pi;b=b/qj;wa=m.embed(a);wb=m.embed(b);variants=[(wa,wb,'univariate_weights')]
 la,lb=unit_lift(a),unit_lift(b)
 if la:variants.append((la[0],wb,'first_coefficient_S21_image_unit_lift'))
 if lb:variants.append((wa,lb[0],'second_coefficient_S21_image_unit_lift'))
 if la and lb:variants.append((la[0],lb[0],'both_S21_image_unit_lifts'))
 for A,B,kind in variants:
  residual=U-A*m.poly(by[i]['N'])-B*m.poly(by[j]['N']);C,rem=divmod(residual,Nc);assert not rem
  weights={i:A,j:B,carrier:C};weights={key:w for key,w in weights.items()if w}
  token=tuple((key,str(w))for key,w in sorted(weights.items()))
  if token in seen:continue
  seen.add(token);coefficients=[];anchors=[]
  for key,w in weights.items():
   terms=m.terms(w);coefficients.append(dict(source=key,q=by[key]['q'],e=by[key]['e'],actual_N=by[key]['N'],polynomial_weight=terms))
   if len(terms)<=64 and max(x+y for x,y,v in terms)<=16 and units.decompose({(x,y):v for x,y,v in terms})is not None:anchors.append(key)
  score=(not bool(anchors),sum(len(a['polynomial_weight'])for a in coefficients),max(len(v)for a in coefficients for x,y,v in a['polynomial_weight']),sum(mass[key]for key in weights))
  powers=[0]*21;powers[17]=powers[18]=1
  found.append((score,dict(word=4294971424,coefficients=coefficients,target_unit_N=m.terms(U),target_known_S21_powers=powers,unit_anchor_source=min(anchors,key=lambda key:mass[key])if anchors else None,all_unit_anchor_sources=anchors,quotient_weight_construction=kind,unknown_polynomial_inverse_used=False)))
found.sort(key=lambda x:x[0]);candidates=[dict(c,heuristic_score=list(score))for score,c in found[:6]]
result=dict(status='EXACT_PAIR_QUOTIENT_UNIT_IDENTITIES_FRESH_CURRENT_COMPONENT_BINDING_AND_INDEPENDENT_SYMPY_PENDING',component_input_raw_sha256=data['input_raw_sha256'],current_changed_sources_excluded=sorted(changed),unique_small_quotient_polynomials=len(selected),pair_identity_variants=len(found),candidates=candidates,seconds=time.monotonic()-start)
Path('work/8262_pair_quotient_unit_candidates.json').write_text(json.dumps(result,indent=2)+'\n');print('LOW_DEGREE_PAIR_QUOTIENT_UNIT_IDENTITIES',len(selected),len(found),result['seconds'],flush=True)
for C in candidates:print(C['heuristic_score'],[a['source']for a in C['coefficients']],C['all_unit_anchor_sources'],C['quotient_weight_construction'],flush=True)
