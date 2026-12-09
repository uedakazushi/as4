from pathlib import Path
import json,gzip,hashlib,subprocess,shutil,time,os,datetime
cpath=Path('work/7937_discovery_S21_branch_chain.json');c=json.loads(cpath.read_text())
old=Path(c['active_prefix']+'_matrix.bin.gz');new=Path(c['active_prefix']+'_matrix.bin.zst');tmp=Path(str(new)+'.incomplete')
assert old.is_file()and not new.exists()and not tmp.exists()
start=time.monotonic();expected=c['active_raw_sha256'];h=hashlib.sha256();n=0
def sha_file(p):
 h=hashlib.sha256()
 with open(p,'rb')as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
old_bytes=old.stat().st_size;old_compressed_sha=sha_file(old)
with open(tmp,'wb')as dst:
 p=subprocess.Popen(['zstd','-9','--long=27','--check','--single-thread','-c'],stdin=subprocess.PIPE,stdout=dst)
 try:
  with gzip.open(old,'rb')as src:
   for b in iter(lambda:src.read(1048576),b''):
    if shutil.disk_usage('/tmp').free<32*1024*1024:raise RuntimeError('free32MiB guard; original parent retained')
    h.update(b);n+=len(b);p.stdin.write(b)
  p.stdin.close();assert p.wait()==0
 except BaseException:
  p.kill();p.wait();raise
assert h.hexdigest()==expected
h2=hashlib.sha256();n2=0
p=subprocess.Popen(['zstd','-d','-c',str(tmp)],stdout=subprocess.PIPE)
for b in iter(lambda:p.stdout.read(1048576),b''):h2.update(b);n2+=len(b)
assert p.wait()==0 and h2.hexdigest()==expected and n2==n
os.replace(tmp,new)
new_bytes=new.stat().st_size;new_sha=sha_file(new)
manifest=dict(status='PASS_FULL_RAW_IDENTITY_BEFORE_ORIGINAL_GZIP_RECLAMATION',old=str(old),new=str(new),old_compressed_bytes=old_bytes,new_compressed_bytes=new_bytes,old_compressed_sha256=old_compressed_sha,new_compressed_sha256=new_sha,raw_bytes=n,raw_sha256=expected,old_gzip_CRC_EOF_and_new_zstd_checksum_EOF_checked=True,unit_steps_unchanged=2,full_unit_steps_unchanged=160,restore_to_legacy_gzip_command='zstd -d -c '+str(new)+' | gzip -1 -n > '+str(old),physical_codec='zstd9_window27_checksum_single_thread',required_native_reader='work/7956_S21_codec_actual_stream_IO.hpp',seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
Path('work/7962_discovery_parent_lossless_zstd_repacking.json').write_text(json.dumps(manifest,indent=2)+'\n')
c.update(active_matrix_file=str(new),active_matrix_physical_codec='zstd',lossless_physical_repacking_certificate='work/7962_discovery_parent_lossless_zstd_repacking.json')
cpath.write_text(json.dumps(c,indent=2)+'\n')
old.unlink()
print(json.dumps(manifest),flush=True)
