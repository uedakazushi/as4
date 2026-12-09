"""Bind a known-unit linear functional to three actual source coordinates.
The prospective source is restored through the exact protected E inverse.
"""
from pathlib import Path
import json,struct,gzip,hashlib,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
search=json.load(open('work/8385_source1464_functional_search.json'));old=json.load(open('work/8385_transposed_source1464.json'));assert search['input_raw_sha256']==old['input_raw_sha256'];C=search['candidates'][0];mapping=old['mapping'];assert C['target_unit_polynomial']=='tau'
raw=struct.pack('<IIII',0x41533456,21,0,len(C['coefficients']));proof=[];total=S.Poly(0,k,t,domain='QQ')
for i,r in enumerate(C['coefficients']):
 actual=mapping[r['source']];assert(actual['q'],actual['e'],actual['N'])==(r['q'],r['e'],r['actual_N']);Q=S.Poly.from_dict({(a,b):S.Rational(v)for a,b,v in r['polynomial_weight']},(k,t),domain='QQ');content,P=Q.primitive();q=content/S.Rational(actual['q']);e=[-v for v in actual['e']];raw+=struct.pack('<II',i,1)+item(actual['word'],P.as_expr(),q,e);N=S.Poly.from_dict({(a,b):S.Integer(v)for a,b,v in actual['N']},(k,t),domain='QQ');total+=Q*N;proof.append(dict(word=actual['word'],q=str(q),e=e,N=[[a,b,str(v)]for(a,b),v in P.as_dict().items()],actual_source_record=actual))
assert total==S.Poly(t,k,t,domain='QQ');path='work/8386_source1464_functional_scalars.bin.gz';fsha=save(path,raw)
E=json.load(open('work/8379_G10_triangular_independent_certificate.json'));op=next(o for o in E['operations']if o['destination']==1464);assert len(op['donors'])==2
raw=struct.pack('<IIII',0x41533456,21,0,len(op['donors']))
for d in op['donors']:raw+=struct.pack('<II',d['source'],1)+item(0,S.Poly.from_dict({(a,b):S.Integer(v)for a,b,v in d['literal_N']},(k,t)).as_expr(),-S.Rational(d['literal_q']),d['literal_e'])
sp='work/8386_inverse_E_source1464_scalars.bin.gz';ssha=save(sp,raw)
report=dict(status='PASS_INDEPENDENT_ACTUAL_THREE_COORDINATE_KNOWN_UNIT_FUNCTIONAL_AND_EXACT_INVERSE_E_SOURCE_SCALARS',actual_source_input_raw_sha256=old['input_raw_sha256'],source=1464,target_known_unit='tau',target_known_S21_powers=[0,1]+[0]*19,functional_file=path,functional_raw_sha256=fsha,functional_terms=proof,inverse_E_source_file=sp,inverse_E_source_raw_sha256=ssha,inverse_E_donors=[d['source']for d in op['donors']],E_ops_raw_sha256=E['ops_raw_sha256'],actual_inverse_E_output_binding_pending=True,unknown_polynomial_inverse_used=False,actual_module_operation_applied=False)
Path('work/8386_split_column_functional_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('EXACT_THREE_COORDINATE_FUNCTIONAL_TAU_AND_INVERSE_E_SCALARS_PASS',len(proof))
