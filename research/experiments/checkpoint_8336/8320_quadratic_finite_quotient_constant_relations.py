"""Find constant K relations in the three-dimensional finite quotient.
Only columns protected from the pending complete source E are considered.
"""
from pathlib import Path
exec(Path('work/8313_quadratic_carrier_number_field_units.py').read_text().split('candidates=[]')[0])
word=17592186175744;by={r['source']:r for r in data['records']if r['word']==word};mass={r['source']:r['NN']for r in data['source_mass']};excluded={o['destination']for o in json.load(open('work/8309_complete_linear_division_candidates.json'))['operations']};F1=fieldpoly(by[1419]['N']);assert F1.degree()==3;basis={};answer=None

def reduce(P,W,sign):
 while not P.is_zero and P.degree()in basis:
  B,V=basis[P.degree()];c=P.rep.LC();P-=B.mul_ground(c)
  for key,value in V.items():
   W[key]=W.get(key,K.zero)+sign*c*value
   if W[key]==K.zero:del W[key]
 return P,W
for key in sorted(by,key=lambda key:(mass[key],key)):
 if key in excluded or key in [178,1419]:continue
 P=fieldpoly(by[key]['N']).rem(F1);P,W=reduce(P,{key:K.one},-1)
 if not P.is_zero:
  c=K.exquo(K.one,P.rep.LC());P=P.mul_ground(c);W={key:c*v for key,v in W.items()};basis[P.degree()]=(P,W)
 rem,W=reduce(S.Poly(1,t,domain=K),{},+1);print('QUADRATIC_FINITE_K_BASIS',key,len(basis),rem.degree(),flush=True)
 if rem.is_zero:answer=W;break
candidates=[]
if answer:
 total=S.Poly(1,t,domain=K)
 for key,value in answer.items():total-=fieldpoly(by[key]['N']).mul_ground(value)
 Q=total.exquo(F1);weights={key:lift(S.Poly.from_dict({(0,):K.to_sympy(value)},t,domain=K))for key,value in answer.items()};weights[1419]=lift(Q)
 residual=m.one-sum((W*m.poly(by[key]['N'])for key,W in weights.items()),m.zero);C,rem=divmod(residual,m.k*m.k+m.k+1);assert not rem;weights[178]=C
 assert sum((W*m.poly(by[key]['N'])for key,W in weights.items()),m.zero)==m.one
 coeff=[dict(source=key,q=by[key]['q'],e=by[key]['e'],actual_N=by[key]['N'],polynomial_weight=m.terms(W))for key,W in weights.items()if W]
 count=sum(len(r['polynomial_weight'])for r in coeff);digits=max(len(v)for r in coeff for x,y,v in r['polynomial_weight']);print('QUADRATIC_FINITE_K_UNIT',len(coeff),count,digits,flush=True)
 candidates.append(dict(word=word,carrier=178,coefficients=coeff,target_unit_N=[[0,0,'1']],target_known_S21_powers=[0]*21,unit_anchor_source=None,all_unit_anchor_sources=[],unknown_polynomial_inverse_used=False,polynomial_weight_terms=count,max_weight_coefficient_characters=digits))
Path('work/8320_quadratic_finite_K_unit_candidates.json').write_text(json.dumps(dict(status='EXACT_FINITE_K_QUOTIENT_POSITIVE_FULL_QQ_LIFTS_REQUIRE_INDEPENDENT_ZZ',input_raw_sha256=data['input_raw_sha256'],basis_rank=len(basis),protected_from_pending_E=True,candidates=candidates,seconds=time.monotonic()-start),indent=2)+'\n')
