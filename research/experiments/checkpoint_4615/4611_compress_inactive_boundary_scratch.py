from pathlib import Path
import gzip,hashlib,json,shutil,time
st=time.monotonic();files=[Path('work/4602_boundary_one/run'+str(j)+'_state.bin')for j in range(4)];old=Path('work/4520_closed_r2_necessity_lift.txt')
if old.exists():files.append(old)
records=[]
def digest(f):
 h=hashlib.sha256()
 for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
for source in files:
 if not source.exists():continue
 before=source.stat();target=Path(str(source)+'.gz')
 with source.open('rb')as f:sha=digest(f)
 if target.exists():
  with gzip.open(target,'rb')as f:assert digest(f)==sha
 else:
  temp=Path(str(target)+'.partial')
  with source.open('rb')as a,temp.open('wb')as b:
   with gzip.GzipFile(filename='',fileobj=b,mode='wb',mtime=0)as z:shutil.copyfileobj(a,z,1024*1024)
  with gzip.open(temp,'rb')as f:assert digest(f)==sha
  temp.replace(target)
 after=source.stat();assert (before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns);source.unlink();records.append({'source':str(source),'gzip':str(target),'raw_bytes':before.st_size,'gzip_bytes':target.stat().st_size,'sha256':sha,'roundtrip_verified':True,'source_mtime_unchanged_during_compression':True});Path('work/4611_inactive_scratch_compression_manifest.json').write_text(json.dumps(records,indent=2)+'\n');print('LOSSLESS_INACTIVE_SCRATCH_COMPRESSED',source.name,before.st_size-target.stat().st_size,time.monotonic()-st,flush=True)
print('TOTAL_FREED_BYTES',sum(r['raw_bytes']-r['gzip_bytes']for r in records),flush=True)
