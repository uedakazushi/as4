from pathlib import Path
import json,gzip,hashlib,shutil,os,time,datetime
chainpath=Path('work/7800_verified_S21_original_L_batch_chain.json');c=json.loads(chainpath.read_text());assert c['completed_unit_pivots_from_original_PL_root']==160 and c['active_prefix'].endswith('batch31');p=Path(c['active_prefix']+'_matrix.bin.gz');expected=c['active_raw_sha256'];v=json.load(open(c['active_literal_replay_certificate']));w=json.load(open('work/7800_S21_original_L_batch31_literal_restore.json'));assert v['output_raw_sha256']==w['output_raw_sha256']==expected and w['mode']=='restore'
packing=json.load(open('work/7920_inactive_diagnostics_and_pools_lossless_packing.json'));assert shutil.disk_usage(p.parent).free>=packing['required_free_bytes'];tmp=p.with_name(p.name+'.gzip6_repack.incomplete');assert not tmp.exists();manifest=Path('work/7921_active_matrix_lossless_gzip6_repacking.json');start=time.monotonic();record=dict(status='REPACK_IN_PROGRESS_OLD_ACTIVE_MATRIX_RETAINED',path=str(p),new_temporary_path=str(tmp),input_raw_sha256=expected,old_compressed_bytes=p.stat().st_size,old_compressed_sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest(),compression_level_before=1,compression_level_after=6,old_active_retained_until_full_new_RAW_validation=True,mathematics_and_literal_operators_unchanged=True)
def save():manifest.write_text(json.dumps(record,indent=2)+'\n')
save();rawhash=hashlib.sha256();n=0
try:
 with gzip.open(p,'rb')as src,tmp.open('wb')as f:
  with gzip.GzipFile(filename='',fileobj=f,mode='wb',compresslevel=6,mtime=0)as dst:
   while b:=src.read(1024*1024):
    if shutil.disk_usage(p.parent).free<32*1024*1024:raise RuntimeError('NEW_REPACK_FREE_SPACE_GUARD_32MiB_OLD_ACTIVE_RETAINED')
    if time.monotonic()-start>600:raise RuntimeError('NEW_REPACK_BOUNDED600SECONDS_OLD_ACTIVE_RETAINED')
    rawhash.update(b);dst.write(b);n+=len(b)
    if n%(128*1024*1024)==0:record.update(raw_bytes_copied=n,seconds=time.monotonic()-start);save();print('LOSSLESS_MATRIX_REPACK_RAW_BYTES',n,'seconds',time.monotonic()-start,flush=True)
  f.flush();os.fsync(f.fileno())
 if rawhash.hexdigest()!=expected:raise RuntimeError('ORIGINAL_FULL_RAW_HASH_CHANGED_OLD_ACTIVE_RETAINED')
 newhash=hashlib.sha256();newbytes=0
 with gzip.open(tmp,'rb')as src:
  while b:=src.read(1024*1024):newhash.update(b);newbytes+=len(b)
 if newhash.hexdigest()!=expected or newbytes!=n:raise RuntimeError('NEW_FULL_RAW_HASH_OR_BYTES_DIFFERS_OLD_ACTIVE_RETAINED')
 now=json.loads(chainpath.read_text());assert now['active_prefix']==c['active_prefix'] and now['active_raw_sha256']==expected
 record.update(status='NEW_GZIP6_ALL_RAW_BYTES_INDEPENDENTLY_READ_HASHED_AND_CRC_EOF_VALIDATED_ATOMIC_REPLACE_PENDING',new_compressed_bytes=tmp.stat().st_size,new_compressed_sha256=hashlib.file_digest(tmp.open('rb'),'sha256').hexdigest(),all_original_RAW_bytes=n,original_full_RAW_sha256=rawhash.hexdigest(),new_full_RAW_sha256=newhash.hexdigest());save();os.replace(tmp,p);record.update(status='PASS_ACTIVE_CACHE_LOSSLESS_GZIP6_REPACK_ALL_ORIGINAL_AND_NEW_RAW_BYTES_HASH_EQUAL_ATOMIC_REPLACE_COMPLETE',bytes_reclaimed=record['old_compressed_bytes']-p.stat().st_size,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),active_prefix_unchanged=c['active_prefix'],active_full_RAW_sha256_unchanged=expected,all_integer_proofs_and_NN_counts_unchanged=True);save()
 state=Path('research/STATE.json');s=json.loads(state.read_text());s['last_checkpoint'].update(S21_active_cache_recompression_manifest=str(manifest),S21_active_cache_encoding='gzip6_same_full_RAW_identity',S21_active_compressed_bytes=p.stat().st_size);state.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n');print('LOSSLESS_ACTIVE_MATRIX_REPACK_PASS',record,flush=True)
except BaseException as exc:
 record.update(status='FAILED_NEW_REPACK_OLD_ACTIVE_MATRIX_RETAINED',failure=str(exc),seconds=time.monotonic()-start,new_incomplete_bytes=tmp.stat().st_size if tmp.exists() else 0);save()
 if tmp.exists():tmp.unlink()
 raise
