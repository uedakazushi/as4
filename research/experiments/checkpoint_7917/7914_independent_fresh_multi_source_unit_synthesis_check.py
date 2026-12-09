from pathlib import Path
import json,sympy as S,math
k,t=S.symbols('k tau');s=json.load(open('work/7913_batch31_exact_multi_source_unit_combinations.json'));actual=json.load(open('work/7912_batch31_units_and_unique_small_actual_numerators.json'));assert s['input_raw_sha256']==actual['input_raw_sha256'];lookup={(r['source'],r['word']):r for r in actual['records']};checks=0;negative=0
for r in s['candidates']:
 summ=0;den=1
 for c in r['coefficients']:
  a=lookup[(c['source'],r['word'])];assert a['N']==c['actual_N'] and a['q']==c['q'] and a['e']==c['e'];N=sum(S.Integer(n)*k**aa*t**bb for aa,bb,n in c['actual_N']);weight=S.Rational(c['QQ_weight']);summ+=weight*N;den=math.lcm(den,int(weight.q));assert weight!=0 and S.Rational(c['q'])!=0;checks+=1
 assert S.Poly(S.expand(den*(summ-1)),k,t,domain='ZZ').is_zero;checks+=1
 c=r['coefficients'][0];N=sum(S.Integer(n)*k**aa*t**bb for aa,bb,n in c['actual_N']);assert S.expand(summ+N-1)!=0;negative+=1
out=dict(status='PASS_INDEPENDENT_SYMPY_ALL_HASH_BOUND_MULTI_SOURCE_NUMERATOR_UNIT_IDENTITIES_ONLY_NO_COLUMN_OPERATION',input_raw_sha256=s['input_raw_sha256'],exact_checks=checks,weight_plus_one_negative_controls=negative,candidate_count=len(s['candidates']),smallest_source_support=min((r['source_count']for r in s['candidates']),default=None),full_column_preconditioner_applied=False)
Path('work/7914_independent_fresh_multi_source_unit_synthesis_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
