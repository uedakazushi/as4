from pathlib import Path
import gzip,hashlib,json,time
st=time.monotonic();p=Path('work/4434_full_surjection_low_column_degree_state.bin');dst=p.with_suffix(p.suffix+'.gz');h=hashlib.sha256()
with p.open('rb')as f,dst.open('wb')as raw,gzip.GzipFile(filename='',mode='wb',fileobj=raw,compresslevel=3,mtime=0)as g:
 while True:
  block=f.read(1048576)
  if not block:break
  h.update(block);g.write(block)
v=hashlib.sha256()
with gzip.open(dst,'rb')as f:
 while True:
  block=f.read(1048576)
  if not block:break
  v.update(block)
assert h.digest()==v.digest();report={'status':'PASS_STREAM_ROUNDTRIP_SHA256','original':str(p),'compressed':str(dst),'original_bytes':p.stat().st_size,'compressed_bytes':dst.stat().st_size,'sha256':h.hexdigest(),'seconds':time.monotonic()-st};Path('work/4444_unused_state_compression.json').write_text(json.dumps(report,indent=2)+'\n');p.unlink();print(report)
