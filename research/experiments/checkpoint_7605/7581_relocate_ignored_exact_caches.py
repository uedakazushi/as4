from pathlib import Path
import json,subprocess,shutil,hashlib,datetime
files=[Path(c['base_point_cache'])for c in json.load(open('work/7467_exact_virtual_point_operator_cache.json'))['cases']]+list(Path('work').glob('7570_*.json.gz'))
records=[]
for p in files:
 if p.is_symlink():continue
 assert subprocess.run(['git','ls-files','--error-unmatch',str(p)],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode!=0
 assert subprocess.run(['git','check-ignore','-q',str(p)]).returncode==0
 dst=Path('/tmp/as4-research')/p.name;assert not dst.exists();sha=hashlib.file_digest(p.open('rb'),'sha256').hexdigest();shutil.copy2(p,dst);assert hashlib.file_digest(dst.open('rb'),'sha256').hexdigest()==sha
 size=p.stat().st_size;p.unlink();p.symlink_to(dst);records.append(dict(path=str(p),target=str(dst),bytes=size,compressed_sha256=sha))
Path('work/7581_ignored_exact_cache_byte_preserving_relocation.json').write_text(json.dumps(dict(status='PASS_IGNORED_CACHE_RELOCATION_IDENTICAL_BYTES_AND_STABLE_PATH_SYMLINKS',time=datetime.datetime.now(datetime.timezone.utc).isoformat(),files=records,bytes_freed=sum(c['bytes']for c in records),scope='No tracked artifact or required physical261 base removed; exact point cache paths and bytes retained.'),indent=2)+'\n')
print('RELOCATED',len(records),sum(c['bytes']for c in records),flush=True)
