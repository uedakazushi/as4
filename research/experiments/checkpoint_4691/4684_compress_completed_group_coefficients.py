from pathlib import Path
import json,gzip,hashlib,subprocess,time
st=time.monotonic();r=json.load(open('work/4252_low_memory_reconstruction_returned.json'));assert r['status']=='ALL608_SUBSET_RATIONAL_PROPOSALS_RETURNED_NOT_QQ_IDENTITY_PROOF' and all(v['exit_code']==0 for v in r['finished'].values());merged=Path(r['output']);assert hashlib.file_digest(merged.open('rb'),'sha256').hexdigest()==r['sha256'];records=[]
for group in range(4):
 p=Path('work/4250_global_low_memory_groups/group'+str(group)+'/coefficients.txt');assert p.is_file();check=subprocess.run(['fuser',str(p)],stdout=subprocess.PIPE,stderr=subprocess.PIPE);assert check.returncode==1 and not check.stdout;digest=hashlib.file_digest(p.open('rb'),'sha256').hexdigest();size=p.stat().st_size;out=Path(str(p)+'.gz');assert not out.exists()
 with p.open('rb') as src,out.open('wb') as raw,gzip.GzipFile(fileobj=raw,filename='',mode='wb',compresslevel=3,mtime=0) as dst:
  while block:=src.read(1048576):dst.write(block)
 h=hashlib.sha256();total=0
 with gzip.open(out,'rb') as src:
  while block:=src.read(1048576):h.update(block);total+=len(block)
 assert total==size and h.hexdigest()==digest and hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==digest
 rec={'group':group,'source':str(p),'gzip':str(out),'source_bytes':size,'gzip_bytes':out.stat().st_size,'source_sha256':digest,'gzip_sha256':hashlib.file_digest(out.open('rb'),'sha256').hexdigest(),'roundtrip_verified':True,'merged608_proposal_SHA_verified_before_compression':r['sha256'],'inactive_output_only_not_ff_save':True};p.unlink();records.append(rec);Path('work/4684_completed_group_coefficients_compression_manifest.json').write_text(json.dumps({'records':records,'seconds':time.monotonic()-st},indent=2)+'\n');print('LOSSLESS_INACTIVE_GROUP_OUTPUT_COMPRESSION',group,size,out.stat().st_size,time.monotonic()-st,flush=True)
