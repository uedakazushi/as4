from pathlib import Path
import gzip,hashlib,json,time,os
paths=['work/3030_D0_exact_P_linear_targets.json','work/3048_D0_pending_field_module.sing','work/3611_III_degree_first_probe_state.bin','work/3606_III_exact_phase2_state.bin','work/4283_q1_liftstd_one.txt','work/4387_boundary_D_continued_state.bin'];reports=[];st=time.monotonic();manifest=Path('work/4484_large_scratch_compression_manifest.json')
for name in paths:
 p=Path(name);before=p.stat();dst=Path(str(p)+'.gz');tmp=Path(str(dst)+'.new');assert not dst.exists() and not tmp.exists();h=hashlib.sha256()
 with p.open('rb')as source,tmp.open('wb')as raw,gzip.GzipFile(filename='',mode='wb',fileobj=raw,compresslevel=3,mtime=0)as out:
  while True:
   block=source.read(1048576)
   if not block:break
   h.update(block);out.write(block)
 v=hashlib.sha256();size=0
 with gzip.open(tmp,'rb')as source:
  while True:
   block=source.read(1048576)
   if not block:break
   v.update(block);size+=len(block)
 after=p.stat();assert (before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns) and size==before.st_size and h.digest()==v.digest();os.replace(tmp,dst);record={'original':str(p),'archive':str(dst),'original_bytes':before.st_size,'archive_bytes':dst.stat().st_size,'sha256':h.hexdigest(),'roundtrip_exact':True,'seconds':time.monotonic()-st};reports.append(record);manifest.write_text(json.dumps({'status':'LOSSLESS_VERIFIED_ARCHIVES_RAW_REMOVED_AFTER_EACH_RECORD','records':reports},indent=2)+'\n');p.unlink();print(record,flush=True)
print('TOTAL_BYTES_FREED',sum(r['original_bytes']-r['archive_bytes']for r in reports),flush=True)
