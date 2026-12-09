from pathlib import Path
import gzip,hashlib,json,time,os
p=Path('work/4378_boundary_D_bezout_state.bin');dest=p.with_suffix(p.suffix+'.gz');temp=dest.with_suffix(dest.suffix+'.tmp');start=time.monotonic();h=hashlib.sha256();n=0
with p.open('rb')as f,gzip.open(temp,'wb',compresslevel=1)as g:
 while True:
  b=f.read(8*1024*1024)
  if not b:break
  h.update(b);n+=len(b);g.write(b)
v=hashlib.sha256();m=0
with gzip.open(temp,'rb')as f:
 while True:
  b=f.read(8*1024*1024)
  if not b:break
  v.update(b);m+=len(b)
assert n==m and h.digest()==v.digest();os.replace(temp,dest);rec={'original':str(p),'gzip':str(dest),'uncompressed_bytes':n,'sha256':h.hexdigest(),'compressed_bytes':dest.stat().st_size,'verified_streaming_round_trip':True,'seconds':time.monotonic()-start};Path('work/4386_large_state_compression.json').write_text(json.dumps(rec,indent=2)+'\n');p.unlink();print(rec,flush=True)
