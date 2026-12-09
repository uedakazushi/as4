from pathlib import Path
import gzip,hashlib,json,subprocess,shutil,datetime
pairs=[('work/8309_complete_linear_division_candidates.json','work/8309_complete_linear_division_candidates.json.gz'),('work/8287_after9_actual_source_multipliers.json','research/experiments/checkpoint_8298/8287_after9_actual_source_multipliers.json.gz'),('work/8293_after9_all_role_multipliers.json','research/experiments/checkpoint_8298/8293_after9_all_role_multipliers.json.gz')];records=[]
for a,b in pairs:
 p=Path(a);backup=Path(b);assert p.is_file()and backup.is_file()and not p.is_symlink();assert not subprocess.check_output(['git','ls-files','--',a],text=True).strip();assert subprocess.run(['fuser','--',a],capture_output=True).returncode==1
 sha=hashlib.file_digest(p.open('rb'),'sha256').hexdigest();n=p.stat().st_size;h=hashlib.sha256();count=0
 with gzip.open(backup,'rb')as f:
  for block in iter(lambda:f.read(1048576),b''):h.update(block);count+=len(block)
 assert count==n and h.hexdigest()==sha
 records.append(dict(original=a,bytes=n,sha256=sha,exact_gzip_backup=b,gzip_sha256=hashlib.file_digest(backup.open('rb'),'sha256').hexdigest(),restore_python=f"import gzip,shutil; shutil.copyfileobj(gzip.open({b!r},'rb'),open({a!r},'wb'))"))
out=Path('work/8322_reclaimed_discovery_JSONs.json');out.write_text(json.dumps(dict(status='ALL_EXACT_BACKUPS_CHECKED_BEFORE_RECLAIM',files=records),indent=2)+'\n')
for r in records:Path(r['original']).unlink()
out.write_text(json.dumps(dict(status='PASS_INACTIVE_SOURCE_DISCOVERY_JSONS_EXACT_BACKUP_AND_RESTORE_RECORDED',files=records,bytes_reclaimed=sum(r['bytes']for r in records),workspace_free=shutil.disk_usage('.').free,utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2)+'\n');print('EXACT_INACTIVE_DISCOVERY_JSONS_RECLAIMED',sum(r['bytes']for r in records),shutil.disk_usage('.').free)
