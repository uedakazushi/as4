from pathlib import Path
import struct,gzip,json,hashlib
from fractions import Fraction
r=json.load(open('work/8000_unit04_exact_unit_combinations.json'));ind=json.load(open('work/8001_unit04_synthesis_independent_certificate.json'))
assert ind['candidate_count']==15
def txt(s):
 b=str(s).encode();return struct.pack('<I',len(b))+b
out=[]
for i,c in enumerate([a for a in r['candidates']if a['source_count']==4]):
 A=next(a for a in c['coefficients']if a['source']==1437);others=[a for a in c['coefficients']if a!=A]
 b=struct.pack('<IIII',0x41533456,21,0,len(others));literals=[]
 for B in others:
  q=-Fraction(B['QQ_weight'])/Fraction(A['QQ_weight'])*Fraction(A['q'])/Fraction(B['q']);e=[x-y for x,y in zip(A['e'],B['e'])]
  b+=struct.pack('<IIQ',B['source'],1,0)+txt(q)+struct.pack('<21q',*e)+struct.pack('<II',1,0)+txt(1);literals.append(dict(source=B['source'],q=str(q),e=e,N=1))
 path='/tmp/as4-research/8002_four_source_unit'+str(i)+'_scalars.bin.gz';Path(path).write_bytes(gzip.compress(b,mtime=0))
 out.append(dict(file=path,raw_sha256=hashlib.sha256(b).hexdigest(),input_raw_sha256=r['input_raw_sha256'],source_a=1437,pivot_word=c['word'],donors=[x['source']for x in others],donor_literals=literals,expected_pivot=dict(q=str(Fraction(A['q'])/Fraction(A['QQ_weight'])),e=A['e'],N=1),source_AXPY_operations=3,matrix_operation_applied=False))
Path('work/8002_four_source_unit_candidate_scalars.json').write_text(json.dumps(out,indent=2)+'\n');print([(a['pivot_word'],a['raw_sha256'])for a in out])
