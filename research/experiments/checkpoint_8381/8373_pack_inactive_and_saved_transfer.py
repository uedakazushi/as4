from pathlib import Path
import gzip,hashlib,json,subprocess,shutil,datetime
records=[]
for p in Path('work/8370_transfer_blobs').glob('*.bin'):
 b=p.read_bytes();assert subprocess.check_output(['git','cat-file','blob',p.stem])==b
 records.append(dict(kind='exact_saved_git_blob',path=str(p),bytes=len(b),git_blob=p.stem,sha256=hashlib.sha256(b).hexdigest()))
assert json.load(open('work/8370_transfer_remote_save_receipt.json'))['status'].startswith('PASS_')
p=Path('work/7470_virtual_point_degree4_constraints.json');assert p.is_file()and not p.is_symlink()
assert not subprocess.check_output(['git','ls-files','--',str(p)]).strip()
assert subprocess.run(['fuser','--',str(p)],capture_output=True).returncode==1
b=p.read_bytes();q=Path(str(p)+'.gz');assert not q.exists()
with gzip.GzipFile(str(q),'wb',mtime=0,compresslevel=3)as z:z.write(b)
assert gzip.decompress(q.read_bytes())==b
record=dict(kind='inactive_virtual_point_discovery_lossless_pack',path=str(p),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),backup=str(q),backup_bytes=q.stat().st_size,backup_sha256=hashlib.sha256(q.read_bytes()).hexdigest(),restore_python=f'import gzip,shutil; shutil.copyfileobj(gzip.open({str(q)!r},"rb"),open({str(p)!r},"wb"))');records.append(record)
out=Path('work/8373_inactive_and_saved_transfer_reclamation.json');out.write_text(json.dumps(dict(status='PASS_ALL_BYTE_IDENTITIES_BEFORE_RECLAMATION',records=records),indent=2)+'\n')
for r in records:Path(r['path']).unlink()
print('LOSSLESS_RECLAIM',sum(r['bytes']-r.get('backup_bytes',0)for r in records),'FREE',shutil.disk_usage('.').free)
