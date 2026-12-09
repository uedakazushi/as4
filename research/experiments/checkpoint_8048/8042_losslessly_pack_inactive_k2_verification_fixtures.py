from pathlib import Path
import gzip,hashlib,json,os,time,datetime,shutil
start=time.monotonic()
root=Path('/tmp/as4-k2-four-A-9lpb8d1b/work')
names=['6447_conditional_k2_all_pf_rational_tau_input.bin','6446_conditional_k2_full_pf_prescribed_prefix_residual.bin','6433_conditional_k2_rational_tau_input.bin','6431_conditional_k2_known_unit_prefix_residual.bin']
dest=Path('/tmp/as4-research/8042_inactive_verification_fixture_byte_backups');dest.mkdir(exist_ok=True)
manifest=Path('work/8042_inactive_k2_fixture_lossless_reclamation.json')
record=dict(status='LOSSLESS_INACTIVE_VERIFICATION_FIXTURE_PACKING_IN_PROGRESS',scope='Only four listed inactive conditional-k2 replay fixtures; all foundational active parent modules and operators untouched',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),files=[],tmp_free_before=shutil.disk_usage('/tmp').free,reclaimed_bytes=0)
for name in names:
 p=root/name;assert p.is_file()and not p.is_symlink()
 n=p.stat().st_size;sha=hashlib.file_digest(p.open('rb'),'sha256').hexdigest();out=dest/(sha+'.bin.gz')
 if not out.exists():
  temp=Path(str(out)+'.incomplete')
  with p.open('rb')as src,gzip.GzipFile(str(temp),'wb',compresslevel=6,mtime=0)as dst:
   for b in iter(lambda:src.read(1048576),b''):
    assert shutil.disk_usage('/tmp').free>32*1024**2 and time.monotonic()-start<180
    dst.write(b)
  os.replace(temp,out)
 h=hashlib.sha256();count=0
 with gzip.open(out,'rb')as src:
  for b in iter(lambda:src.read(1048576),b''):h.update(b);count+=len(b)
 assert count==n and h.hexdigest()==sha
 entry=dict(old_inactive_fixture=str(p),original_bytes=n,raw_sha256=sha,complete_byte_backup_gzip=str(out),backup_bytes=out.stat().st_size,backup_compressed_sha256=hashlib.file_digest(out.open('rb'),'sha256').hexdigest(),independent_full_decompression_CRC_EOF_RAW_checked=True,canonical_repository_source_modified=False,restore_python="import pathlib,gzip,shutil; p=pathlib.Path("+repr(str(p))+");p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfileobj(gzip.open("+repr(str(out))+",'rb'),p.open('wb'))")
 record['files'].append(entry);manifest.write_text(json.dumps(record,indent=2)+'\n')
 # Every old byte is independently recoverable before reclaiming this inactive copy.
 p.unlink();record['reclaimed_bytes']+=n
 record['tmp_free_current']=shutil.disk_usage('/tmp').free;manifest.write_text(json.dumps(record,indent=2)+'\n')
 print('INACTIVE_FIXTURE_COMPLETE_BYTES_PRESERVED_THEN_RECLAIMED',name,n,out.stat().st_size,flush=True)
record.update(status='PASS_ALL_FOUR_INACTIVE_FIXTURES_BYTE_EXACT_BACKUPS_INDEPENDENT_RAW_CRC_CHECKED_BEFORE_RECLAMATION',tmp_free_after=shutil.disk_usage('/tmp').free,seconds=time.monotonic()-start)
manifest.write_text(json.dumps(record,indent=2)+'\n');print('LOSSLESS_FIXTURE_PACKING_PASS',record['tmp_free_after']-record['tmp_free_before'],flush=True)
