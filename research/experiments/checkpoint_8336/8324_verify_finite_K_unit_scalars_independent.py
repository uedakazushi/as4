from pathlib import Path
import json,struct,sympy as S,sys,time
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
found=json.load(open('work/8320_quadratic_finite_K_unit_candidates.json'));data=json.load(open('work/8312_quadratic_carrier_actual_numerators.json'));mass=json.load(open('work/8316_current_source_zero_certificate.json'))
assert found['input_raw_sha256']==data['input_raw_sha256']==mass['input_raw_sha256']
A=min(mass['actual_zero_source_keys']);by={(r['source'],r['word']):r for r in data['records']};out=[];checks=0;start=time.monotonic()
def poly(ts):return S.Poly.from_dict({(a,b):S.Rational(q)for a,b,q in ts},k,t,domain='QQ')
for i,c in enumerate(found['candidates']):
 raw=struct.pack('<IIII',0x41533456,21,0,len(c['coefficients']));entries=b'';total=S.Poly(0,k,t,domain='QQ')
 for B in c['coefficients']:
  actual=by[B['source'],c['word']];assert(actual['q'],actual['e'],actual['N'])==(B['q'],B['e'],B['actual_N'])
  weight=poly(B['polynomial_weight']);N=poly(B['actual_N']);total+=weight*N
  content,primitive=weight.primitive();q=-content/S.Rational(B['q']);e=[-x for x in B['e']];entry=item(0,primitive.as_expr(),q,e)
  assert S.Poly(q*primitive.as_expr()+weight.as_expr()/S.Rational(B['q']),k,t,domain='QQ').is_zero;checks+=1
  raw+=struct.pack('<II',B['source'],1)+entry;entries+=struct.pack('<I',B['source'])+entry
 U=poly(c['target_unit_N']);assert total==U
 assert U==S.Poly(S.prod(f**e for f,e in zip(SF,c['target_known_S21_powers'])),k,t,domain='QQ')
 assert total+S.Poly(1,k,t,domain='QQ')!=U
 scalar='work/8324_quotient_unit_candidate'+str(i)+'_scalars.bin.gz';sh=save(scalar,raw)
 opsraw=struct.pack('<III',0x41533445,28,21)+txt(found['input_raw_sha256'])+struct.pack('<I',1)+struct.pack('<II',A,len(c['coefficients']))+entries+struct.pack('<I',2**32-1)+txt('protected_source_donors_only')
 ops='work/8324_quotient_unit_candidate'+str(i)+'_source_ops.bin.gz';oh=save(ops,opsraw)
 out.append(dict(file=scalar,raw_sha256=sh,input_raw_sha256=found['input_raw_sha256'],source_a=A,pivot_word=c['word'],donors=[b['source']for b in c['coefficients']],source_ops_file=ops,source_ops_raw_sha256=oh,source_AXPY_summands=len(c['coefficients']),expected_unit_polynomial=str(U.as_expr()),actual_zero_source_certificate='work/8316_current_source_zero_certificate.json',actual_source_A_all_rows_zero=True,unknown_polynomial_inverse_used=False))
 print('INDEPENDENT_QUOTIENT_UNIT_PASS',i,c['word'],flush=True)
Path('work/8324_actual_zero_auxiliary_candidate_scalars.json').write_text(json.dumps(out,indent=2)+'\n')
Path('work/8324_actual_zero_auxiliary_independent_certificate.json').write_text(json.dumps(dict(status='PASS_ACTUAL_LIFTED_UNIVARIATE_XGCD_IDENTITIES_FULL_BIVARIATE_SYMPY_S21_UNIT_AND_LITERAL_R_SCALARS',input_raw_sha256=found['input_raw_sha256'],source_a=A,candidates=len(out),independent_Sympy_donor_terms=checks,all_actual_records_matched=True,actual_source_A_zero_by_full_RAW_pinned_scan=True,unknown_polynomial_inverse_used=False,actual_module_operation_applied=False,seconds=time.monotonic()-start),indent=2)+'\n')
print('INDEPENDENT_QUOTIENT_LIFT_ALL_PASS',len(out),time.monotonic()-start,flush=True)
