from pathlib import Path
import gzip,struct,hashlib,json,time
st=time.monotonic()
def digest(path):
 raw=gzip.decompress(Path(path).read_bytes());magic,unused,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x41533458 and nt==0;pos=16;columns={};terms=0
 for j in range(ns):
  key,n=struct.unpack_from('<II',raw,pos);pos+=8;rows={}
  for i in range(n):
   start=pos;rk,nn=struct.unpack_from('<QI',raw,pos);pos+=12
   for k in range(nn):ln=struct.unpack_from('<I',raw,pos+12)[0];pos+=16+ln;terms+=1
   rows[rk]=hashlib.sha256(memoryview(raw)[start:pos]).digest()
  h=hashlib.sha256();h.update(struct.pack('<II',key,n))
  for rk,dh in sorted(rows.items()):h.update(struct.pack('<Q',rk));h.update(dh)
  columns[key]=h.digest()
 assert pos==len(raw);h=hashlib.sha256()
 for key,dh in sorted(columns.items()):h.update(struct.pack('<I',key));h.update(dh)
 return {'canonical_matrix_sha256':h.hexdigest(),'columns':ns,'integer_terms':terms,'raw_bytes':len(raw)}
old='work/4811_tzero_generic_source_rank_stage5';new='work/4813_cached_replay_old_stage5';a=digest(old+'_state.bin.gz');b=digest(new+'_state.bin.gz');assert a==b,(a,b)
for suffix in ['_pivots.txt','_operations.txt']:assert Path(old+suffix).read_bytes()==Path(new+suffix).read_bytes(),('EXACT_OPERATION_MISMATCH',suffix)
report={'status':'PASS_CACHED_FACTOR_REPLAY_EXACT_SAME_ALL4577188_INTEGER_TERMS_AND_OPERATION_LOGS_AS_UNCACHED_STAGE5','matrix_digest':a,'uncached_report':json.load(open(old+'_report.json')),'cached_report':json.load(open(new+'_report.json')),'seconds':time.monotonic()-st};Path('work/4814_cached_replay_equivalence.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
