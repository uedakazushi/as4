from pathlib import Path
import gzip,json,hashlib,subprocess,shutil,datetime
names=['work/6037_native_optimized_Q_GB_state.json','work/6052_native_compact_GB_degree4_state.json','work/7386_projected270_raw_degree3.json'];records=[]
for name in names:
 p=Path(name);assert p.is_file()and not p.is_symlink();assert not subprocess.check_output(['git','ls-files','--',name]).strip();assert subprocess.run(['fuser','--',name],capture_output=True).returncode==1
 raw=p.read_bytes();sha=hashlib.sha256(raw).hexdigest();backup=Path(name+'.gz')
 if not backup.exists():
  with gzip.GzipFile(str(backup),'wb',mtime=0,compresslevel=3)as z:z.write(raw)
 assert gzip.decompress(backup.read_bytes())==raw
 record=dict(original=name,bytes=len(raw),sha256=sha,backup=str(backup),backup_bytes=backup.stat().st_size,backup_sha256=hashlib.file_digest(backup.open('rb'),'sha256').hexdigest(),restore_python=f'import gzip,shutil; shutil.copyfileobj(gzip.open({str(backup)!r},"rb"),open({name!r},"wb"))');records.append(record)
 Path('work/8440_inactive_discovery_JSON_packing.json').write_text(json.dumps(dict(status='ALL_EXISTING_ITEMS_EXACT_BACKUP_VERIFIED_BEFORE_RAW_RECLAMATION',records=records),indent=2)+'\n');p.unlink()
out=dict(status='PASS_INACTIVE_UNTRACKED_DISCOVERY_JSONS_LOSSLESS_PACK_AND_EXACT_RESTORE_COMMANDS',records=records,net_reclaimed_bytes=sum(r['bytes']-r['backup_bytes']for r in records),workspace_free=shutil.disk_usage('.').free,utc=datetime.datetime.now(datetime.timezone.utc).isoformat());Path('work/8440_inactive_discovery_JSON_packing.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT_INACTIVE_JSON_PACKING_PASS',out['net_reclaimed_bytes'],out['workspace_free'])
