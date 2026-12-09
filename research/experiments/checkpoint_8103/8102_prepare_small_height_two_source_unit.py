from pathlib import Path
from fractions import Fraction
import json,struct,gzip,hashlib,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
r=json.load(open('work/8100_unit10_general_degree2_candidates.json'));C=r['candidates'][0];assert C['source_count']==2 and C['unit_anchor_source']==1180 and C['word']==8858370064
records={(x['source'],x['word']):x for x in json.load(open('work/8090_after_unit10_fresh_small_numerators.json'))['records']};B={x['source']:x for x in C['coefficients']};A=B[1180];D=B[1201];total=0
for v in B.values():
 assert(v['q'],v['e'],v['actual_N'])==(records[v['source'],C['word']]['q'],records[v['source'],C['word']]['e'],records[v['source'],C['word']]['N'])
 a=S.Poly.from_dict({(i,j):S.Rational(q)for i,j,q in v['polynomial_weight']},(k,t));N=S.Poly.from_dict({(i,j):S.Integer(q)for i,j,q in v['actual_N']},(k,t));total+=a.as_expr()*N.as_expr()
assert S.expand(total)==1 and A['polynomial_weight']==[[0,0,'-1/28']]and D['polynomial_weight']==[[0,0,'1/28']]
q=Fraction(A['q'])/Fraction(D['q']);e=[a-b for a,b in zip(A['e'],D['e'])]
raw=struct.pack('<IIII',0x41533456,21,0,1)+struct.pack('<II',1201,1)+item(0,1,str(q),e);path='work/8102_two_source_low_height_scalars.bin.gz';sh=save(path,raw)
result=dict(status='PASS_INDEPENDENT_SYMPY_TWO_LINEAR_TAU_NUMERATORS_DIFFER_BY_28_AND_LITERAL_R_SOURCE_COMBINATION_CANDIDATE',input_raw_sha256=r['input_raw_sha256'],source_a=1180,donors=[1201],pivot_word=C['word'],file=path,raw_sha256=sh,source_AXPY_summands=1,literal_known_unit_coefficient=dict(q=str(q),e=e,N=[[0,0,1]]),expected_pivot_QQ_factor=str(-28*Fraction(A['q'])),expected_pivot_known_S21_powers=A['e'],coefficient_polynomial_degree=0,coefficient_height_small_QQ_and_known_factors_only=True,unknown_polynomial_inverse_used=False,actual_D_NN_and_target_after_G_still_require_full_native_preview=True,matrix_operation_applied=False)
Path('work/8102_two_source_low_height_candidate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
