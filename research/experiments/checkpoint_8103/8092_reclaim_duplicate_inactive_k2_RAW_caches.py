"""Recover workspace capacity using existing byte-exact inactive fixture backups.
Only the four explicitly listed, untracked conditional-k2 replay caches are removed.
The original root and all current full-source parents/operators remain untouched.
"""
from pathlib import Path
import hashlib,json,gzip,subprocess,time,datetime,shutil
start=time.monotonic();old=json.load(open('work/8042_inactive_k2_fixture_lossless_reclamation.json'));result=[]
for record in old['files']:
 p=Path('work')/Path(record['old_inactive_fixture']).name
 assert p.is_file()and not p.is_symlink()
 assert not subprocess.check_output(['git','ls-files','--',str(p)],text=True).strip()
 assert p.stat().st_size==record['original_bytes']and hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==record['raw_sha256']
 backup=Path(record['complete_byte_backup_gzip']);assert backup.is_file()and backup.stat().st_size==record['backup_bytes']and hashlib.file_digest(backup.open('rb'),'sha256').hexdigest()==record['backup_compressed_sha256']
 h=hashlib.sha256();n=0
 with gzip.open(backup,'rb')as source:
  for block in iter(lambda:source.read(1048576),b''):h.update(block);n+=len(block)
 assert h.hexdigest()==record['raw_sha256']and n==p.stat().st_size
 result.append(dict(original_untracked_generated_cache=str(p.resolve()),RAW_bytes=n,raw_sha256=h.hexdigest(),byte_exact_backup=str(backup),backup_compressed_sha256=record['backup_compressed_sha256'],backup_bytes=record['backup_bytes'],full_backup_decompression_CRC_EOF_and_original_RAW_hash_verified=True,restore_python=f"import gzip,shutil; shutil.copyfileobj(gzip.open({str(backup)!r},'rb'),open({str(p.resolve())!r},'wb'))"))
# Write every exact restoration command before reclaiming any duplicate.
manifest=Path('work/8092_duplicate_inactive_RAW_cache_reclamation.json');r=dict(status='ALL_FOUR_ORIGINAL_AND_BACKUP_BYTES_VERIFIED_BEFORE_RECLAMATION',scope='Four inactive untracked conditional-k2 RAW cache copies only; retained compressed backups and all foundational/active modules unchanged',files=result,workspace_free_before=shutil.disk_usage('.').free,utc=datetime.datetime.now(datetime.timezone.utc).isoformat());manifest.write_text(json.dumps(r,indent=2)+'\n')
for record in result:Path(record['original_untracked_generated_cache']).unlink()
r.update(status='PASS_FOUR_INACTIVE_DUPLICATE_RAW_CACHES_RECLAIMED_WITH_FULL_BYTE_EXACT_BACKUPS',reclaimed_bytes=sum(x['RAW_bytes']for x in result),workspace_free_after=shutil.disk_usage('.').free,seconds=time.monotonic()-start);manifest.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items()if k!='files'}),flush=True)
