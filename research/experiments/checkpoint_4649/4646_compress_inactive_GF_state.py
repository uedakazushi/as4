from pathlib import Path
import gzip,hashlib,json,subprocess,time
p=Path('work/4265_invariant_flat_D0_GF.bin');assert p.is_file();r=subprocess.run(['fuser',str(p)],stdout=subprocess.PIPE,stderr=subprocess.PIPE);assert r.returncode==1 and not r.stdout
for driver in ['work/4252_run_low_memory_groups.py','work/4184_verify_global_residual_witness.py']:assert '4265' not in Path(driver).read_text()
st=time.monotonic();size=p.stat().st_size;digest=hashlib.sha256(p.read_bytes()).hexdigest();target=Path(str(p)+'.gz');assert not target.exists()
with p.open('rb') as src,gzip.GzipFile(filename='',mode='wb',compresslevel=3,mtime=0,fileobj=target.open('wb')) as dst:
 while block:=src.read(1048576):dst.write(block)
h=hashlib.sha256();total=0
with gzip.open(target,'rb') as src:
 while block:=src.read(1048576):h.update(block);total+=len(block)
assert total==size and h.hexdigest()==digest and hashlib.sha256(p.read_bytes()).hexdigest()==digest
r={'source':str(p),'gzip':str(target),'source_bytes':size,'gzip_bytes':target.stat().st_size,'source_sha256':digest,'gzip_sha256':hashlib.sha256(target.read_bytes()).hexdigest(),'roundtrip_verified':True,'not_open_by_any_process':True,'active_FF_drivers_do_not_reference_source':True,'seconds':time.monotonic()-st};p.unlink();Path('work/4646_inactive_GF_compression_manifest.json').write_text(json.dumps(r,indent=2)+'\n');print(r)
