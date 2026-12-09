from pathlib import Path
import json,gzip,struct,hashlib
from fractions import Fraction
s=json.load(open('work/7940_discovery_batch01_exact_unit_combinations.json'));branch=json.load(open('work/7937_discovery_S21_branch_chain.json'));assert s['input_raw_sha256']==branch['active_raw_sha256'];out=[]
for i,c in enumerate(s['candidates'][:2]):
 assert c['source_count']==10;a=c['coefficients'][0];wa=Fraction(a['QQ_weight'])/Fraction(a['q']);raw=bytearray(struct.pack('<IIII',0x41533456,21,0,9));donors=[]
 for b in c['coefficients'][1:]:
  q=-(Fraction(b['QQ_weight'])/Fraction(b['q']))/wa;e=[x-y for x,y in zip(a['e'],b['e'])];z=str(q).encode();raw+=struct.pack('<IIQI',b['source'],1,0,len(z))+z+struct.pack('<21q',*e)+struct.pack('<III',1,0,1)+b'1';donors.append(b['source'])
 p=Path('/tmp/as4-research/7941_discovery_unit_candidate'+str(i)+'_scalars.bin.gz');p.write_bytes(gzip.compress(raw,mtime=0));out.append(dict(index=i,file=str(p),raw_sha256=hashlib.sha256(raw).hexdigest(),parent_prefix=branch['active_prefix'],input_raw_sha256=s['input_raw_sha256'],source_a=a['source'],pivot_word=c['word'],donors=donors,source_AXPY_operations=9,discovery_only=True,full_parent_membership_proved=False))
Path('work/7941_ten_source_discovery_unit_candidates.json').write_text(json.dumps(out,indent=2)+'\n');print([(x['source_a'],x['pivot_word'],x['donors'])for x in out])
