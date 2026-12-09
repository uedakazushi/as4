from pathlib import Path
import struct,json,gzip,hashlib
original=json.load(gzip.open('work/6805_thirteen_unit_redundant_row_candidates_finite_matrix.json.gz','rt'));drops=set()
for file in ['work/6813_actual_exact_row_reduction_report.json','work/6818_actual_exact_three_row_reduction_report.json','work/6832_rebased_actual_exact_three_row_reduction_report.json']:drops.update(json.load(open(file))['removed_rows'])
rows=[(word,values)for word,values in zip(original['word_rows'],original['row_values'])if word not in drops];p=original['prime'];state=0x7138AF25;weights=[]
for _ in range(4):
 w=[]
 for _ in original['keys']:
  state^=(state<<13)&0xffffffff;state^=state>>17;state^=(state<<5)&0xffffffff;state&=0xffffffff;w.append(state%p)
 weights.append(w)
with open('work/6833_current_finite_fingerprints.bin','wb')as f:
 f.write(struct.pack('<IIII',0x41534634,p,len(rows),len(original['keys'])))
 for word,values in rows:
  fp=[sum(a*b for a,b in zip(values,w))%p for w in weights];f.write(struct.pack('<Q4I',word,*fp))
current=dict(original,word_rows=[word for word,v in rows],row_values=[v for word,v in rows])
with gzip.open('work/6833_current_finite_matrix.json.gz','wt',compresslevel=1)as f:json.dump(current,f,separators=(',',':'))
source=Path('work/6832_rebased_actual_exact_three_row_reduction_factorized.bin.gz');r=dict(status='FINITE_FINGERPRINTS_ONLY_AFTER_EXACT_RETAINED_ROW_PROJECTIONS',source=str(source),source_compressed_sha256=hashlib.file_digest(source.open('rb'),'sha256').hexdigest(),words=len(rows),source_columns=original['source_count'],target_columns=original['target_count'],prime=p,kappa=original['kappa'],tau=original['tau'],removed_certified_rows=sorted(drops),seed='0x7138AF25',fingerprint_dimension=4,scope='Candidate discovery only. Actual polynomial row syzygies and unit deleted coefficients still required.')
Path('work/6833_current_finite_fingerprints.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],len(rows),'rows',len(drops),'certified row deletions')
