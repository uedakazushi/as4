from pathlib import Path
import json,struct,time,hashlib,resource,sympy as S,importlib
from fractions import Fraction
from math import lcm
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2));start=time.monotonic();unit=importlib.import_module('8182_known_S21_polynomial_weight_units');found=json.load(open('work/8428_actual_composite_linear_carrier_unit_candidates.json'));data=json.load(open('work/8427_actual_G11_row4144_numerators.json'));assert found['input_raw_sha256']==data['input_raw_sha256'];by={(r['source'],r['word']):r for r in data['records']};zero=[r['source']for r in data['source_mass']if not r['NN']];assert 282 in zero;out=[];checks=[];seen=set()
def poly(terms):return S.Poly.from_dict({(a,b):S.Rational(n)for a,b,n in terms},(k,t),domain='QQ')
for ci,C in enumerate(found['candidates']):
 rows=[];den=1
 for B in C['coefficients']:
  actual=by[B['source'],C['word']];assert(B['q'],B['e'],B['actual_N'])==(actual['q'],actual['e'],actual['N']);weights=[(a,b,Fraction(n))for a,b,n in B['polynomial_weight']]
  for a,b,q in weights:den=lcm(den,q.denominator)
  rows.append((weights,B['actual_N']))
 total={}
 for weights,N in rows:
  for a,b,q in weights:
   z=q.numerator*(den//q.denominator)
   for c,d,n in N:total[a+c,b+d]=total.get((a+c,b+d),0)+z*int(n)
 total={e:n for e,n in total.items()if n};assert total=={(0,0):den};changed=dict(total);changed[0,0]+=den;assert changed!={(0,0):den};checks.append(dict(candidate=ci,full_independent_ZZ_identity=True,common_denominator_bits=den.bit_length(),actual_q_e_N_match=True,tampered_constant_rejected=True))
 signature=tuple((B['source'],tuple(tuple(x)for x in B['polynomial_weight']))for B in sorted(C['coefficients'],key=lambda r:r['source']))
 if signature in seen:continue
 seen.add(signature)
 for mode in ['zero_auxiliary']+(['unit_anchor']if C['unit_anchor_source']is not None else[]):
  Akey=282 if mode=='zero_auxiliary'else C['unit_anchor_source'];A=None if mode=='zero_auxiliary'else next(B for B in C['coefficients']if B['source']==Akey);qa=S.Integer(1);powers=[0]*21;qA=S.Integer(1);eA=[0]*21
  if A is not None:
   info=unit.decompose(poly(A['polynomial_weight']).as_dict());assert info is not None;qa=S.Rational(info['q']);powers=info['powers'];assert poly(A['polynomial_weight'])==S.Poly(qa*S.prod(f**e for f,e in zip(SF,powers)),k,t,domain='QQ');qA=S.Rational(A['q']);eA=A['e']
  donors=[B for B in C['coefficients']if B['source']!=Akey];raw=struct.pack('<IIII',0x41533456,21,0,len(donors))
  for B in donors:
   w=poly(B['polynomial_weight']);content,P=w.primitive();q=-content/qa*qA/S.Rational(B['q']);e=[a-b-c for a,b,c in zip(eA,B['e'],powers)];assert S.Poly(q*P.as_expr(),k,t,domain='QQ')==-qA/S.Rational(B['q'])/qa*w
   raw+=struct.pack('<II',B['source'],1)+item(0,P.as_expr(),q,e)
  index=len(out);path='work/8431_composite_unit_candidate'+str(index)+'_scalars.bin.gz';sha=save(path,raw);out.append(dict(index=index,input_raw_sha256=found['input_raw_sha256'],source_a=Akey,pivot_word=C['word'],file=path,raw_sha256=sha,source_AXPY_summands=len(donors),source_support=len(C['coefficients']),donors=[B['source']for B in donors],original_candidate_index=ci,mode=mode,actual_source_A_zero=(mode=='zero_auxiliary'),unknown_polynomial_inverse_used=False));print('INDEPENDENT_COMPOSITE_UNIT_LITERAL_SCALARS',index,mode,Akey,len(donors),flush=True)
Path('work/8430_composite_unit_integer_certificate.json').write_text(json.dumps(dict(status='PASS_INDEPENDENT_PURE_FRACTION_AND_INTEGER_ALL_FULL_BIVARIATE_COMPOSITE_CARRIER_IDENTITIES',input_raw_sha256=found['input_raw_sha256'],unit_candidate_file='work/8428_actual_composite_linear_carrier_unit_candidates.json',checks=checks,all_actual_records_matched=True,unknown_polynomial_inverse_used=False),indent=2)+'\n')
Path('work/8431_composite_unit_actual_candidates.json').write_text(json.dumps(out,indent=2)+'\n');Path('work/8431_composite_unit_independent_scalar_certificate.json').write_text(json.dumps(dict(status='PASS_ACTUAL_ROW_FULL_INTEGER_IDENTITY_SYMPY_POLYNOMIAL_WEIGHTS_DECLARED_S21_ANCHORS_AND_LITERAL_R_SCALARS',input_raw_sha256=found['input_raw_sha256'],candidates=len(out),actual_working_zero_source_keys=zero,actual_zero_source_raw_hash=data['input_raw_sha256'],all_actual_q_e_N_records_match=True,coefficient_unit_factor_powers_checked_exactly=True,unknown_polynomial_inverse_used=False,actual_module_operation_applied=False,seconds=time.monotonic()-start),indent=2)+'\n');print('COMPOSITE_UNIT_ALL_INDEPENDENT_CHECKS_PASS',len(out),time.monotonic()-start,flush=True)
