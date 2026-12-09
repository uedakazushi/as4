from pathlib import Path
import gzip,struct,json,hashlib,time
start=time.monotonic();old=Path('work/6902_after_row_replay_unit_prefix_factorized.bin.gz');new=Path('work/6912_current309_exact_pair_reduction_factorized.bin.gz');proof=json.load(open('work/6912_current309_exact_pair_reduction_report.json'));drops=set(proof['removed_rows']);assert len(drops)==4 and all(r['valid']and r['all_augmented_columns_independent_ZZ_checked']==649 and r['actual_target_row_plus_one_rejected']for r in proof['relations'])
class Reader:
 def __init__(self,p):self.f=gzip.open(p,'rb');self.h=hashlib.sha256();self.n=0
 def read(self,n):
  b=self.f.read(n);assert len(b)==n;self.h.update(b);self.n+=n;return b
 def end(self):assert self.f.read(1)==b'';self.f.close()
a=Reader(old);b=Reader(new);header=a.read(16);assert header==b.read(16)and struct.unpack('<IIII',header)==(0x41533456,13,646,3);kept=removed=0;target=[]
for j in range(649):
 key,nr=struct.unpack('<II',a.read(8));nkey,nnr=struct.unpack('<II',b.read(8));assert key==nkey;actual=terms=degree=0
 for _ in range(nr):
  pre=a.read(12);word,nq=struct.unpack('<QI',pre);q=a.read(nq+104);nbytes=a.read(4);nn=struct.unpack('<I',nbytes)[0];record=bytearray(pre+q+nbytes);thisdegree=0
  for _ in range(nn):
   h=a.read(8);ex,nc=struct.unpack('<II',h);assert ex>>16==0;thisdegree=max(thisdegree,(ex&255)+(ex>>8));record+=h+a.read(nc)
  if word in drops:removed+=1;continue
  assert bytes(record)==b.read(len(record)),('RETAINED_RECORD_CHANGED',key,word);kept+=1;actual+=1;terms+=nn;degree=max(degree,thisdegree)
 assert actual==nnr
 if j>=646:target.append(dict(key=key,rows=nnr,unknown_numerator_terms=terms,unknown_total_degree=degree))
a.end();b.end();r=dict(status='PASS_STREAMING_ALL_ACTUAL_RETAINED_BYTES_IDENTICAL_EXACTLY_FOUR_CERTIFIED_ROWS_REMOVED',input=str(old),output=str(new),input_compressed_sha256=hashlib.file_digest(old.open('rb'),'sha256').hexdigest(),output_compressed_sha256=hashlib.file_digest(new.open('rb'),'sha256').hexdigest(),input_uncompressed_sha256=a.h.hexdigest(),output_uncompressed_sha256=b.h.hexdigest(),input_uncompressed_bytes=a.n,output_uncompressed_bytes=b.n,all_columns_checked=649,retained_actual_entry_records_all_bytes_compared=kept,removed_actual_entry_records=removed,removed_rows=sorted(drops),target_final_statistics=target,all_remaining_values_unscaled_and_unchanged=True,streaming_bounded_memory=True,seconds=time.monotonic()-start,scope='Serialized exact row projection only, with separately verified all-column identities and reconstruction. No target-zero theorem.')
Path('work/6915_exact_row_projection_byte_audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],kept,target,r['seconds'],flush=True)
