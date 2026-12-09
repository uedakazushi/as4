from pathlib import Path
import shutil,hashlib,gzip,json,os,time,datetime,subprocess
start=time.monotonic();source=Path('/tmp/as4-research/7984_lossless_6369_inactive_partial_module.bin.gz');dest=Path('work/8112_inactive_6369_byte_exact_cache.bin.gz');sha='10d6ee2164f8cc88274da033ce0233626ec7c2981f12955d1112ee11db9831b5'
assert source.is_file()and not source.is_symlink()and source.stat().st_size==251300431 and not dest.exists()
assert hashlib.file_digest(source.open('rb'),'sha256').hexdigest()==sha
assert shutil.disk_usage('.').free>source.stat().st_size+64*1024**2
if shutil.which('fuser'):assert subprocess.run(['fuser','--',str(source)],capture_output=True).returncode==1
shutil.copyfile(source,dest);assert hashlib.file_digest(dest.open('rb'),'sha256').hexdigest()==sha
h=hashlib.sha256();n=0
with gzip.open(dest,'rb')as inp:
 for block in iter(lambda:inp.read(1048576),b''):h.update(block);n+=len(block)
r=dict(status='NEW_FULL_BYTE_CACHE_COPY_AND_CRC_DECODE_VERIFIED_OLD_PATH_PENDING_SYMLINK',original_physical_path=str(source),new_physical_path=str(dest.resolve()),compressed_bytes=dest.stat().st_size,compressed_sha256=sha,RAW_bytes=n,raw_sha256=h.hexdigest(),all_original_path_aliases_preserved=True,scope='Only inactive 6369 packed verification cache moved; original full31/root6319 and all active operators unchanged',utc=datetime.datetime.now(datetime.timezone.utc).isoformat());manifest=Path('work/8112_inactive_6369_cache_byte_relocation.json');manifest.write_text(json.dumps(r,indent=2)+'\n')
source.unlink();source.symlink_to(dest.resolve());assert source.resolve()==dest.resolve()and Path('work/7862_lossless_6369_inactive_partial_module.bin.gz').resolve()==dest.resolve()
r.update(status='PASS_INACTIVE_6369_CACHE_BYTE_EXACT_RELOCATION_ALL_ORIGINAL_ALIASES_PRESERVED',tmp_reclaimed_bytes=dest.stat().st_size,tmp_free_after=shutil.disk_usage('/tmp').free,workspace_free_after=shutil.disk_usage('.').free,seconds=time.monotonic()-start);manifest.write_text(json.dumps(r,indent=2)+'\n');print('INACTIVE_6369_CACHE_RELOCATION_PASS',r['tmp_free_after'],r['workspace_free_after'])
