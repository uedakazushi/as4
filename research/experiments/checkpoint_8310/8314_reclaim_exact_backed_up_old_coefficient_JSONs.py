from pathlib import Path
import json,gzip,hashlib,subprocess,datetime
old=json.load(open('work/8296_full_coefficient_records_lossless_archives.json'));records=[]
for entry in old['files']:
 p=Path(entry['original']);backup=Path(entry['gzip']);assert p.is_file()and backup.is_file()and not p.is_symlink();assert not subprocess.check_output(['git','ls-files','--',str(p)],text=True).strip();assert subprocess.run(['fuser','--',str(p)],capture_output=True).returncode==1
 assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==entry['sha256'];h=hashlib.sha256();n=0
 with gzip.open(backup,'rb')as f:
  for block in iter(lambda:f.read(1048576),b''):h.update(block);n+=len(block)
 assert n==entry['bytes']and h.hexdigest()==entry['sha256'];assert hashlib.file_digest(backup.open('rb'),'sha256').hexdigest()==entry['gzip_sha256'];record=dict(entry,restore_python=f"import gzip,shutil; shutil.copyfileobj(gzip.open({str(backup)!r},'rb'),open({str(p)!r},'wb'))")
 records.append(record)
Path('work/8314_reclaimed_coefficient_JSONs.json').write_text(json.dumps(dict(status='EXACT_FULL_BACKUPS_VERIFIED_BEFORE_RECLAIM',files=records),indent=2)+'\n')
for record in records:Path(record['original']).unlink()
Path('work/8314_reclaimed_coefficient_JSONs.json').write_text(json.dumps(dict(status='PASS_INACTIVE_COEFFICIENT_JSON_BYTES_FULLY_BACKED_UP_AND_RESTORABLE',files=records,bytes_reclaimed=sum(r['bytes']for r in records),all_original_matrix_images_and_Git_bundles_preserved=True,utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2)+'\n');print('INACTIVE_EXACT_JSON_BACKUPS_RECLAIM',sum(r['bytes']for r in records))
