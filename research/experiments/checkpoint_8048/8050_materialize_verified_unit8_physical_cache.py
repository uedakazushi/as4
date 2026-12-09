"""Recover a known full-source RAW module, then save a faster zstd9 physical cache."""
from pathlib import Path
import os,json,time,sys,importlib,subprocess,hashlib,shutil,datetime
sys.path.insert(0,'work');loader=importlib.import_module('7993_complete_source_cache_loader')
start=time.monotonic();cp=Path('work/7937_discovery_S21_branch_chain.json');c=json.loads(cp.read_text())
assert c['local_completed_unit_pivots']==8 and c['local_source_AXPY_operations']==250
expected=c['active_raw_sha256'];image=c['active_durable_image_file'];d=json.load(open(image));n=d['output_RAW_bytes'];assert expected==d['output_raw_sha256']
final=Path('/tmp/as4-research/8050_discovery_unit08_verified_cache_matrix.bin.zst');temp=Path(str(final)+'.incomplete');assert not final.exists()and not temp.exists()
print('KNOWN_RAW_CACHE_RECONSTRUCTION_START',expected,n,flush=True)
fd=loader.materialize(image,expected,n,'work/8050_complete_source_reconstruction')
print('KNOWN_RAW_ALL_SOURCE_BYTES_HASH_AND_SEALS_PASS',time.monotonic()-start,flush=True)
try:
 assert time.monotonic()-start<1350
 os.lseek(fd,0,os.SEEK_SET)
 with temp.open('xb')as output:
  p=subprocess.Popen(['zstd','-9','--long=27','--check','--single-thread','-c'],stdin=subprocess.PIPE,stdout=output)
  try:
   for b in iter(lambda:os.read(fd,1048576),b''):
    if shutil.disk_usage('/tmp').free<32*1024**2 or time.monotonic()-start>1650:raise RuntimeError('cache-only physical free32MiB/whole-time guard')
    p.stdin.write(b)
   p.stdin.close();assert p.wait(timeout=60)==0
  except BaseException:p.kill();p.wait();raise
 h=hashlib.sha256();count=0;p=subprocess.Popen(['zstd','-d','-c',str(temp)],stdout=subprocess.PIPE)
 for b in iter(lambda:p.stdout.read(1048576),b''):h.update(b);count+=len(b)
 assert p.wait()==0 and count==n and h.hexdigest()==expected
 os.replace(temp,final)
 proof=dict(status='PASS_KNOWN_COMPLETE_SOURCE_MODULE_PHYSICAL_ZSTD9_CACHE_FULL_RAW_BYTES_HASH_AND_CHECKSUM',mathematical_operation_applied=False,complete_source_image=image,full_original_parent_retained=True,raw_sha256=expected,RAW_bytes=n,physical_cache=str(final),compressed_bytes=final.stat().st_size,compressed_sha256=hashlib.file_digest(final.open('rb'),'sha256').hexdigest(),sources=d['sources'],targets=d['targets'],kernel_seals=15,local_unit_pivots_unchanged=8,local_source_AXPY_operations_unchanged=250,global_unit_pivots_unchanged=160,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 Path('work/8050_verified_unit8_physical_cache_certificate.json').write_text(json.dumps(proof,indent=2)+'\n')
 current=json.loads(cp.read_text());assert current['active_raw_sha256']==expected and current['local_completed_unit_pivots']==8
 current.update(active_matrix_file=str(final),active_matrix_physical_codec='zstd',lossless_physical_cache_certificate='work/8050_verified_unit8_physical_cache_certificate.json');current['cycles'][-1]['output_matrix_file']=str(final);cp.write_text(json.dumps(current,indent=2)+'\n')
 p=Path('research/STATE.json');s=json.loads(p.read_text());s['last_checkpoint']['S21_discovery_active_matrix_file']=str(final);p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
 print('KNOWN_UNIT8_PHYSICAL_CACHE_COMPLETE',json.dumps(proof),flush=True)
finally:
 os.close(fd)
 if temp.exists():temp.unlink()
