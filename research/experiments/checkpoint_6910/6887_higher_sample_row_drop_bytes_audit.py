from pathlib import Path
import gzip,struct,json,hashlib,time
start=time.monotonic();old='work/6853_actual_large_sparse_row_reduction_factorized.bin.gz';new='work/6883_higher_sample_actual_sparse_row_reduction_factorized.bin.gz';proof=json.load(open('work/6883_higher_sample_actual_sparse_row_reduction_report.json'));drops=set(proof['removed_rows']);assert len(drops)==1 and all(r['actual_target_deleted_row_plus_one_rejected']and r['all_augmented_columns_independent_ZZ_checked']==679 for r in proof['relations_in_deletion_order']if r['valid'])
a=gzip.decompress(Path(old).read_bytes());b=gzip.decompress(Path(new).read_bytes());h=struct.unpack_from('<IIII',a);assert h==struct.unpack_from('<IIII',b)==(0x41533456,13,676,3);ns,nt=h[2:];at=bt=16;kept=removed=0;target_stats=[]
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',a,at);at+=8;nkey,nnr=struct.unpack_from('<II',b,bt);bt+=8;assert key==nkey;actual_kept=0;terms=degree=0
 for _ in range(nr):
  begin=at;word,nq=struct.unpack_from('<QI',a,at);at+=12+nq+13*8;nn=struct.unpack_from('<I',a,at)[0];at+=4;thisdegree=0
  for _ in range(nn):
   e,nc=struct.unpack_from('<II',a,at);at+=8+nc;assert e>>16==0;thisdegree=max(thisdegree,(e&255)+(e>>8))
  if word in drops:removed+=1;continue
  record=a[begin:at];assert record==b[bt:bt+len(record)],('ACTUAL_RETAINED_WORD_RECORD_CHANGED',key,word);bt+=len(record);actual_kept+=1;kept+=1;terms+=nn;degree=max(degree,thisdegree)
 assert actual_kept==nnr
 if j>=ns:target_stats.append(dict(key=key,rows=nnr,unknown_numerator_terms=terms,unknown_total_degree=degree))
assert at==len(a)and bt==len(b)
r=dict(status='PASS_ALL_ACTUAL_RETAINED_ENTRY_BYTES_IDENTICAL_EXACTLY_ONE_CERTIFIED_ROW_REMOVED',input=old,input_compressed_sha256=hashlib.file_digest(Path(old).open('rb'),'sha256').hexdigest(),input_uncompressed_sha256=hashlib.sha256(a).hexdigest(),output=new,output_compressed_sha256=hashlib.file_digest(Path(new).open('rb'),'sha256').hexdigest(),output_uncompressed_sha256=hashlib.sha256(b).hexdigest(),all_columns_checked=ns+nt,retained_actual_entry_records_all_bytes_compared=kept,removed_actual_entry_records=removed,removed_rows=sorted(drops),target_final_statistics=target_stats,all_remaining_values_unscaled_and_unchanged=True,seconds=time.monotonic()-start,scope='Serialized row-projection identity plus separately verified exact row reconstruction. No target-zero or classification claim.')
Path('work/6887_exact_row_drop_serialized_bytes_audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],kept,target_stats,r['seconds'],flush=True)
