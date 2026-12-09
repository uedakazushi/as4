"""Reversible packing of five explicitly inactive, untracked FormIII and fixed-k2 discovery caches."""
from pathlib import Path
import os,json,subprocess,time,hashlib,shutil,datetime
start=time.monotonic();directory=Path('work/8233_inactive_formIII_rank_byte_backups');directory.mkdir(exist_ok=True);records=[];before=shutil.disk_usage('.').free
for name in ['5284_formIII_deviation_heap_M5_state.bin','5280_formIII_parity_allunit_M5_state.bin','5294_formIII_subset_linear_factor_M5_state.bin','5290_formIII_subset_localized_M5_state.bin','6376_sorted_k2_small_coefficient_popov_module.bin']:
 source=Path('work')/name;assert source.is_file()and not source.is_symlink()and source.stat().st_nlink==1
 assert not subprocess.check_output(['git','ls-files','--',str(source)],text=True).strip()
 if shutil.which('fuser'):
  check=subprocess.run(['fuser','--',str(source)],capture_output=True);assert check.returncode==1,'cache is in use or ownership check failed'
 assert name not in Path('work/8121_sparse_source_candidate_chain.json').read_text() and name not in Path('work/7937_discovery_S21_branch_chain.json').read_text()and name not in Path('work/7800_verified_S21_original_L_batch_chain.json').read_text()
 n=source.stat().st_size;sha=hashlib.file_digest(source.open('rb'),'sha256').hexdigest();dest=directory/(sha+'.bin.zst');temp=Path(str(dest)+'.incomplete');assert not dest.exists()and not temp.exists()
 assert shutil.disk_usage('.').free>64*1024**2
 p=subprocess.Popen(['zstd','-q','-3','--long=27','--check','--single-thread','-c',str(source)],stdout=temp.open('xb'),stderr=subprocess.PIPE)
 try:
  deadline=time.monotonic()+180
  while p.poll()is None:
   if time.monotonic()>deadline or shutil.disk_usage('.').free<32*1024**2:raise RuntimeError('inactive cache compression resource guard')
   time.sleep(.5)
  assert p.returncode==0,p.stderr.read().decode()
  p=subprocess.Popen(['zstd','-q','-d','-c',str(temp)],stdout=subprocess.PIPE,stderr=subprocess.PIPE);h=hashlib.sha256();total=0
  for block in iter(lambda:p.stdout.read(1048576),b''):h.update(block);total+=len(block)
  assert p.wait()==0 and h.hexdigest()==sha and total==n
  assert hashlib.file_digest(source.open('rb'),'sha256').hexdigest()==sha
  os.replace(temp,dest);record=dict(original_inactive_generated_cache=str(source.resolve()),RAW_bytes=n,raw_sha256=sha,complete_byte_backup_zstd=str(dest.resolve()),compressed_bytes=dest.stat().st_size,compressed_sha256=hashlib.file_digest(dest.open('rb'),'sha256').hexdigest(),independent_full_decompression_checksum_EOF_RAW_verified=True,restore_python=f"import subprocess; subprocess.run(['zstd','-q','-d','-c',{str(dest.resolve())!r}],stdout=open({str(source.resolve())!r},'wb'),check=True)")
  records.append(record);report=dict(status='VERIFIED_BACKUP_READY_BEFORE_RECLAIMING_THIS_INACTIVE_CACHE',files=records,scope='Only four inactive FormIII caches and the old fixed-k2 small-coefficient Popov discovery cache; current full31/root6319/projection/operator images and all active source caches unchanged',utc=datetime.datetime.now(datetime.timezone.utc).isoformat());Path('work/8233_inactive_formIII_rank_cache_packing.json').write_text(json.dumps(report,indent=2)+'\n')
  source.unlink();print('INACTIVE_BYTE_EXACT_CACHE_PACKED',name,n,dest.stat().st_size,flush=True)
 except BaseException:
  if p.poll()is None:p.kill();p.wait()
  if temp.exists():temp.unlink()
  raise
report.update(status='PASS_FIVE_INACTIVE_DISCOVERY_RAW_CACHES_LOSSLESSLY_PACKED',workspace_free_before=before,workspace_free_after=shutil.disk_usage('.').free,net_reclaimed_bytes=sum(x['RAW_bytes']-x['compressed_bytes']for x in records),seconds=time.monotonic()-start);Path('work/8233_inactive_formIII_rank_cache_packing.json').write_text(json.dumps(report,indent=2)+'\n');print('INACTIVE_FORMIII_CACHE_PACKING_PASS',report['net_reclaimed_bytes'],flush=True)
