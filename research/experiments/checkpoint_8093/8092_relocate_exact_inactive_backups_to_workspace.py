from pathlib import Path
import hashlib,json,gzip,shutil,os,time,datetime
start=time.monotonic();old=json.load(open('work/8042_inactive_k2_fixture_lossless_reclamation.json'));new=Path('work/8092_inactive_fixture_byte_backups');new.mkdir(exist_ok=True);records=[]
assert shutil.disk_usage('.').free>sum(r['backup_bytes']for r in old['files'])+100*1024**2
for r in old['files']:
 source=Path(r['complete_byte_backup_gzip']);dest=new/source.name;assert source.is_file()and not source.is_symlink()and not dest.exists()
 shutil.copyfile(source,dest);assert dest.stat().st_size==r['backup_bytes']and hashlib.file_digest(dest.open('rb'),'sha256').hexdigest()==r['backup_compressed_sha256']
 h=hashlib.sha256();n=0
 with gzip.open(dest,'rb')as inp:
  for block in iter(lambda:inp.read(1048576),b''):h.update(block);n+=len(block)
 assert h.hexdigest()==r['raw_sha256']and n==r['original_bytes']
 records.append(dict(original_backup_path=str(source),new_physical_backup=str(dest.resolve()),compressed_bytes=dest.stat().st_size,compressed_sha256=r['backup_compressed_sha256'],RAW_bytes=n,raw_sha256=h.hexdigest(),full_decompression_CRC_EOF_verified=True,original_restore_paths_preserved_by_symlink=True))
manifest=Path('work/8092_backup_physical_relocation.json');report=dict(status='NEW_PHYSICAL_BACKUP_ALL_BYTES_VERIFIED_OLD_PATHS_PENDING_SYMLINK',files=records,tmp_free_before=shutil.disk_usage('/tmp').free,utc=datetime.datetime.now(datetime.timezone.utc).isoformat());manifest.write_text(json.dumps(report,indent=2)+'\n')
for r in records:
 p=Path(r['original_backup_path']);p.unlink();p.symlink_to(r['new_physical_backup']);assert p.resolve()==Path(r['new_physical_backup'])
report.update(status='PASS_BYTE_EXACT_BACKUPS_RELOCATED_ORIGINAL_RESTORE_PATHS_PRESERVED',tmp_reclaimed_bytes=sum(x['compressed_bytes']for x in records),tmp_free_after=shutil.disk_usage('/tmp').free,workspace_free_after=shutil.disk_usage('.').free,seconds=time.monotonic()-start);manifest.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items()if k!='files'}))
