from pathlib import Path
import gzip,hashlib,json,os,shutil,datetime
inventory=json.load(open('research/experiments/checkpoint_6390/6388_latest_partial_module_inventory.json'))
wanted=['6369_original_exact_tau_weak_popov_resume','6378_sorted_original_small_coefficient_popov_resume']
records=[]
for stem in wanted:
 old=Path('/tmp/as4-research')/(stem+'_module.bin');packed=old.with_name('7814_lossless_'+old.name+'.gz');part=packed.with_suffix('.gz.incomplete')
 row=next(x for x in inventory['reports'] if x['prefix']=='work/'+stem)
 assert row['status']=='PARTIAL_EXACT_TAU_COLUMN_REDUCTION_NO_TARGET_PROOF'
 assert old.is_file() and old.stat().st_size==row['snapshot_bytes'] and not packed.exists() and not part.exists()
 h=hashlib.sha256();count=0
 try:
  with old.open('rb') as src,packed.with_suffix('.gz.incomplete').open('wb') as disk:
   with gzip.GzipFile(filename='',fileobj=disk,mode='wb',compresslevel=6,mtime=0) as out:
    while b:=src.read(4*1024*1024):
     if shutil.disk_usage('/tmp').free<24*1024*1024:raise RuntimeError('free-space guard: original cache retained')
     count+=len(b);h.update(b);out.write(b)
  assert count==row['snapshot_bytes'] and h.hexdigest()==row['snapshot_sha256']
  check=hashlib.sha256();n=0
  with gzip.open(part,'rb') as src:
   while b:=src.read(4*1024*1024):check.update(b);n+=len(b)
  assert check.hexdigest()==row['snapshot_sha256'] and n==count
  part.rename(packed)
 except BaseException:
  if part.exists():part.unlink()
  raise
 record={'status':'PASS_LOSSLESS_GZIP_REOPENED_ALL_BYTES_EQUAL_PINNED_6390_SNAPSHOT','original_raw_cache':str(old),'work_raw_cache_symlink':'work/'+old.name,'compressed_cache':str(packed),'raw_bytes':count,'raw_sha256':h.hexdigest(),'gzip_bytes':packed.stat().st_size,'gzip_sha256':hashlib.file_digest(packed.open('rb'),'sha256').hexdigest(),'inventory':'research/experiments/checkpoint_6390/6388_latest_partial_module_inventory.json','restoration':'gzip -dc '+str(packed)+' > '+str(old),'scope':'Inactive failed partial search cache only. Exact full raw bytes retained losslessly; no theorem, physical base, active S21 matrix, source root, or literal trace removed. Existing work raw symlink needs explicit restoration before future reuse.','utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
 records.append(record)
 Path('work/7814_inactive_partial_module_lossless_cache_manifest.json').write_text(json.dumps({'status':'PASS_LOSSLESS_CACHE_COMPRESSION','files':records},indent=2)+'\n')
 old.unlink()
 print('PASS_COMPRESSED_AND_REOPENED',stem,count,packed.stat().st_size,'released',count-packed.stat().st_size,flush=True)
