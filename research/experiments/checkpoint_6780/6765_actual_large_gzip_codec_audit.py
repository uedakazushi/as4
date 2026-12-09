from pathlib import Path
import gzip,hashlib,json,subprocess,time,shutil
started=time.monotonic();records=[]
def verify_and_remove(raw,compressed):
 raw,compressed=Path(raw),Path(compressed);assert raw.is_file()and compressed.is_file()
 assert not subprocess.check_output(['git','ls-files',str(raw)])and subprocess.run(['git','check-ignore','-q',str(raw)]).returncode==0
 for root in ['research_inputs','code']:
  q=subprocess.run(['rg','-l','-F',raw.name,root],capture_output=True,text=True);assert q.returncode==1,(raw,q.stdout)
 h=hashlib.sha256();n=0
 with raw.open('rb')as a,gzip.open(compressed,'rb')as b:
  while True:
   x,y=a.read(1048576),b.read(1048576);assert x==y,'LOSSLESS_FULL_ACTUAL_COMPACT_BYTES_DIFFER'
   if not x:break
   h.update(x);n+=len(x)
 records.append(dict(original=str(raw),compressed=str(compressed),uncompressed_bytes=n,compressed_bytes=compressed.stat().st_size,uncompressed_sha256=h.hexdigest(),compressed_sha256=hashlib.file_digest(compressed.open('rb'),'sha256').hexdigest(),all_decompressed_actual_bytes_compared_directly=True))
 raw.unlink()
verify_and_remove('work/6758_completed_global_L_prefix_factorized.bin','work/6762_actual_large_gzip_roundtrip_factorized.bin.gz')
a=json.load(open('work/6758_completed_global_L_prefix_report.json'));b=json.load(open('work/6762_actual_large_gzip_roundtrip_report.json'));assert b['unit_pivots']==0 and a['target_unit_scales']==b['target_unit_scales']and a['final_target_statistics']==b['final_target_statistics']
raw=Path('work/6750_parallel_global_L_continuation_factorized.bin');compressed=Path(str(raw)+'.gz')
with raw.open('rb')as f,gzip.open(compressed,'wb',compresslevel=1)as g:shutil.copyfileobj(f,g,1048576)
verify_and_remove(raw,compressed)
Path('work/6765_actual_large_gzip_codec_audit.json').write_text(json.dumps(dict(status='PASS_FULL_ACTUAL_LARGE_COMPACT_BYTES_GZIP_CODEC_AND_ALL_TARGET_EXPORT_SCALES',records=records,current_retained_compact='work/6762_actual_large_gzip_roundtrip_factorized.bin.gz',seconds=time.monotonic()-started,scope='Lossless exact stream compression only. Original saved algebraic values unchanged; zero pivot codec run does not mean pivot exhaustion.'),indent=2)+'\n');print('PASS_FULL_ACTUAL_LARGE_COMPACT_BYTES_GZIP_CODEC',records,time.monotonic()-started,flush=True)
