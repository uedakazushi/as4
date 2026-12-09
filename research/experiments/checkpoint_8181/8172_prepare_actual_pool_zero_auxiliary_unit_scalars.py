from pathlib import Path
import json,struct,gzip,hashlib,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
found=json.load(open('work/8171_after7_cost_degree4_candidates.json'));data=json.load(open('work/8133_candidate_pool_cycle007_compound_fresh_small_numerators.json'));mass=json.load(open('work/8171_after7_source_mass.json'))
assert found['input_raw_sha256']==data['input_raw_sha256']==mass['input_raw_sha256']
A=min(mass['actual_zero_source_keys']);bykey={(x['source'],x['word']):x for x in data['records']};out=[];checks=0
for i,c in enumerate([x for x in found['candidates']if x['requires_zero_auxiliary_source']]):
 assert c['unit_anchor_source']is None and all(x['source']!=A for x in c['coefficients'])
 raw=struct.pack('<IIII',0x41533456,21,0,len(c['coefficients']));opentries=b'';total=S.Poly(0,k,t,domain='QQ')
 for B in c['coefficients']:
  actual=bykey[B['source'],c['word']];assert(actual['q'],actual['e'],actual['N'])==(B['q'],B['e'],B['actual_N'])
  weight=S.Poly.from_dict({(a,b):S.Rational(q)for a,b,q in B['polynomial_weight']},(k,t),domain='QQ');N=S.Poly.from_dict({(a,b):S.Integer(q)for a,b,q in B['actual_N']},(k,t),domain='QQ');total+=weight*N
  content,primitive=weight.primitive();q=-content/S.Rational(B['q']);e=[-x for x in B['e']];entry=item(0,primitive.as_expr(),q,e)
  assert S.Poly(q*primitive.as_expr()+weight.as_expr()/S.Rational(B['q']),k,t).is_zero;checks+=1
  raw+=struct.pack('<II',B['source'],1)+entry;opentries+=struct.pack('<I',B['source'])+entry
 U=S.Poly.from_dict({(a,b):S.Rational(q)for a,b,q in c['target_unit_N']},(k,t),domain='QQ')
 assert total==U and S.Poly(S.prod(f**e for f,e in zip(SF,c['target_known_S21_powers'])),k,t,domain='QQ')==U
 assert total+N!=U
 scalar='work/8172_zero_aux_candidate'+str(i)+'_scalars.bin.gz';sh=save(scalar,raw)
 opsraw=struct.pack('<III',0x41533445,28,21)+txt(found['input_raw_sha256'])+struct.pack('<I',1)+struct.pack('<II',A,len(c['coefficients']))+opentries+struct.pack('<I',2**32-1)+txt('protected_source_donors_only')
 ops='work/8172_zero_aux_candidate'+str(i)+'_source_ops.bin.gz';oh=save(ops,opsraw)
 out.append(dict(file=scalar,raw_sha256=sh,input_raw_sha256=found['input_raw_sha256'],source_a=A,pivot_word=c['word'],donors=[x['source']for x in c['coefficients']],source_ops_file=ops,source_ops_raw_sha256=oh,source_AXPY_summands=len(c['coefficients']),expected_unit_polynomial=c['target_unit_polynomial'],actual_zero_source_certificate='work/8171_after7_source_mass.json',actual_source_A_all_rows_zero=True,unknown_polynomial_inverse_used=False))
assert len(out)>=1
Path('work/8172_actual_zero_auxiliary_candidate_scalars.json').write_text(json.dumps(out,indent=2)+'\n')
Path('work/8172_actual_zero_auxiliary_independent_certificate.json').write_text(json.dumps(dict(status='PASS_ACTUAL_MULTI_SOURCE_POLYNOMIAL_UNIT_IDENTITIES_AND_LITERAL_R_SCALARS_WITH_ZERO_AUXILIARY',input_raw_sha256=found['input_raw_sha256'],source_a=A,candidates=len(out),independent_Sympy_donor_terms=checks,actual_source_A_zero_by_full_RAW_pinned_scan=True,no_coefficient_polynomial_inverted=True,actual_module_operation_applied=False),indent=2)+'\n')
print('ACTUAL_ZERO_AUXILIARY_CANDIDATE_SCALARS_PASS',A,len(out),checks)

# Certify that this chosen four-source identity has no S21-unit coefficient.
assert all(S.Poly(f,k,t,domain='QQ').is_irreducible for f in SF)
remainders=[]
for C in found['candidates']:
 if not C['requires_zero_auxiliary_source']:continue
 for B in C['coefficients']:
  rem=S.Poly.from_dict({(a,b):S.Rational(q)for a,b,q in B['polynomial_weight']},(k,t),domain='QQ')
  for f in SF:
   F=S.Poly(f,k,t,domain='QQ')
   while rem.total_degree()>=F.total_degree():
    quotient,residual=S.div(rem,F)
    if not residual.is_zero:break
    rem=quotient
  assert rem.total_degree()>0
  remainders.append(dict(source=B['source'],nonconstant_remainder=str(rem.as_expr())))
p=Path('work/8172_actual_zero_auxiliary_independent_certificate.json');certificate=json.loads(p.read_text());certificate.update(all_four_selected_polynomial_weights_nonunits_in_S21_localization=True,S21_factors_exactly_checked_irreducible_over_QQ=True,weight_factor_stripping_remainders=remainders);p.write_text(json.dumps(certificate,indent=2)+'\n')
