from pathlib import Path
from fractions import Fraction
import json,struct,gzip,hashlib
s=json.load(open('work/7891_batch30_exact_multi_source_unit_combinations.json'));c=s['candidates'][0];assert c['source_count']==3 and c['word']==17596481081344;a=c['coefficients'][0];wa=Fraction(a['QQ_weight'])/Fraction(a['q']);records=[];raw=bytearray(struct.pack('<IIII',0x41533456,21,0,len(c['coefficients'])-1))
for b in c['coefficients'][1:]:
 q=-(Fraction(b['QQ_weight'])/Fraction(b['q']))/wa;e=[x-y for x,y in zip(a['e'],b['e'])];text=str(q).encode();raw+=struct.pack('<IIQI',b['source'],1,0,len(text))+text+struct.pack('<21q',*e)+struct.pack('<III',1,0,1)+b'1';records.append(dict(source=b['source'],lambda_q=str(q),lambda_e=e))
p=Path('/tmp/as4-research/7901_actual_three_source_donor_scalars.bin.gz');p.write_bytes(gzip.compress(raw,mtime=0));out=dict(status='LITERAL_KNOWN_R_SCALARS_PREPARED_NO_SOURCE_OPERATION_APPLIED',input_raw_sha256=s['input_raw_sha256'],source_a=a['source'],pivot_word=c['word'],file=str(p),raw_sha256=hashlib.sha256(raw).hexdigest(),donors=records,predicted_unit_pivot_q=str(1/wa),predicted_unit_pivot_e=a['e']);Path('work/7901_actual_three_source_donor_scalars.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
