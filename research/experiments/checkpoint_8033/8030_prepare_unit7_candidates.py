from pathlib import Path
from fractions import Fraction as F
import json,struct,gzip,hashlib,sympy as S
k,t=S.symbols('k tau')
r=json.load(open('work/8029_post_unit7_known_unit_polynomial_candidates.json'))
def txt(s):
 b=str(s).encode();return struct.pack('<I',len(b))+b
out=[]
for i,c in enumerate(r['candidates']):
 A=c['coefficients'][0];others=c['coefficients'][1:]
 total=sum(S.Rational(x['QQ_weight'])*sum(S.Integer(n)*k**a*t**b for a,b,n in x['actual_N'])for x in c['coefficients'])
 U=sum(S.Rational(n)*k**a*t**b for a,b,n in c['target_unit_N'])
 assert S.expand(total-U)==0
 raw=struct.pack('<IIII',0x41533456,21,0,len(others));literals=[]
 for B in others:
  q=-F(B['QQ_weight'])/F(A['QQ_weight'])*F(A['q'])/F(B['q']);e=[x-y for x,y in zip(A['e'],B['e'])]
  raw+=struct.pack('<IIQ',B['source'],1,0)+txt(q)+struct.pack('<21q',*e)+struct.pack('<II',1,0)+txt(1)
  assert -S.Rational(str(q))*S.Rational(B['q'])==S.Rational(B['QQ_weight'])/S.Rational(A['QQ_weight'])*S.Rational(A['q'])
  literals.append(dict(source=B['source'],q=str(q),e=e,N=1))
 path='work/8030_unit7_candidate'+str(i)+'_scalars.bin.gz';Path(path).write_bytes(gzip.compress(raw,mtime=0))
 out.append(dict(file=path,raw_sha256=hashlib.sha256(raw).hexdigest(),input_raw_sha256=r['input_raw_sha256'],source_a=A['source'],pivot_word=c['word'],donors=[x['source']for x in others],donor_literals=literals,expected_pivot=dict(q=str(F(A['q'])/F(A['QQ_weight'])),e=[a+b for a,b in zip(A['e'],c['target_known_S21_powers'])],N=1),source_AXPY_operations=len(others),matrix_operation_applied=False))
Path('work/8030_unit7_candidate_scalars.json').write_text(json.dumps(out,indent=2)+'\n')
Path('work/8030_unit7_candidates_independent_Sympy.json').write_text(json.dumps(dict(status='PASS_SEVEN_EXACT_KNOWN_UNIT_NUMERATOR_IDENTITIES_AND_NORMALIZED_SOURCE_SCALAR_IDENTITIES',candidates=len(out),scalar_terms=sum(len(x['donors'])for x in out),input_raw_sha256=r['input_raw_sha256'],unknown_polynomial_inverse_used=False,matrix_operation_applied=False),indent=2)+'\n')
print('PREPARED_EXACT_CANDIDATE_SCALARS',len(out),flush=True)
