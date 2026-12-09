from pathlib import Path
import gzip,hashlib,json,subprocess,os,time
st=time.monotonic();manifest=[]
for name,expected,scope in [('work/4730_global_source_rank_stage1_state.bin',None,'INCOMPLETE_FAILED_OUTPUT_NOT_PROOF'),('work/4252_global_witness_coefficients.txt','5a8a6ce4b0c57da5723b50ef665b390aea8cdedde486469f32330b6e59bc1ee4','COMPLETED_GLOBAL_PROPOSAL_INPUT_NOT_CURRENTLY_OPEN')]:
 p=Path(name);output=p.with_name(p.name+'.gz');assert p.is_file() and not output.exists();check=subprocess.run(['fuser',str(p)],stdout=subprocess.PIPE,stderr=subprocess.PIPE);assert check.returncode==1,('FILE_IS_STILL_OPEN',str(p),check.stdout.decode());before=hashlib.sha256();size=0
 with p.open('rb') as source,output.open('wb') as raw,gzip.GzipFile(filename='',fileobj=raw,mode='wb',compresslevel=1,mtime=0) as target:
  while True:
   b=source.read(1<<20)
   if not b:break
   before.update(b);size+=len(b);target.write(b)
 digest=before.hexdigest()
 if expected:assert digest==expected
 restored=hashlib.sha256();count=0
 with gzip.open(output,'rb') as source:
  while True:
   b=source.read(1<<20)
   if not b:break
   restored.update(b);count+=len(b)
 assert restored.hexdigest()==digest and count==size;check=subprocess.run(['fuser',str(p)],stdout=subprocess.PIPE,stderr=subprocess.PIPE);assert check.returncode==1;p.unlink();r={'original_path':str(p),'gzip_path':str(output),'original_sha256':digest,'original_bytes':size,'gzip_bytes':output.stat().st_size,'roundtrip_verified':True,'scope':scope,'restore_command':'gzip -dk '+str(output)};manifest.append(r);Path('work/4731_completed_input_compression_manifest.json').write_text(json.dumps({'status':'PASS_LOSSLESS_INACTIVE_INPUT_COMPRESSION_SHA_ROUNDTRIP','records':manifest},indent=2)+'\n');print('LOSSLESS_INACTIVE_FILE_COMPRESSED',str(p),size,output.stat().st_size,scope,time.monotonic()-st,flush=True)
print('COMPLETED_BOTH_SHA_ROUNDTRIP_COMPRESSIONS',time.monotonic()-st,flush=True)
