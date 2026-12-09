"""Own the immutable full RAW cache for this bounded computation and its children."""
from pathlib import Path
import os,fcntl,hashlib,json,subprocess,time
start=time.monotonic();cpath=Path('work/7937_discovery_S21_branch_chain.json');c=json.loads(cpath.read_text())
source=Path(c['active_matrix_file']);durable=Path('/tmp/as4-research/7968_complete_discovery_source_image.vinput')
v=json.load(open('work/7970_complete_discovery_source_image_full_RAW_check.json'));expected=c['active_raw_sha256']
assert v['raw_sha256']==expected and v['sources']==685 and v['targets']==3 and source.suffix=='.zst'
fd=os.memfd_create('as4_bounded_full_source_cache',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);h=hashlib.sha256();n=0
available=int(next(x.split()[1]for x in Path('/proc/meminfo').read_text().splitlines()if x.startswith('MemAvailable:')))*1024
assert available>v['RAW_bytes']+2*1024**3
p=subprocess.Popen(['zstd','-d','-c',str(source)],stdout=subprocess.PIPE)
for data in iter(lambda:p.stdout.read(1048576),b''):
 h.update(data);n+=len(data);view=memoryview(data)
 while view:
  z=os.write(fd,view);assert z>0;view=view[z:]
assert p.wait()==0 and n==v['RAW_bytes'] and h.hexdigest()==expected
os.lseek(fd,0,os.SEEK_SET);h2=hashlib.sha256()
for data in iter(lambda:os.read(fd,1048576),b''):h2.update(data)
assert h2.hexdigest()==expected;fcntl.fcntl(fd,1033,15);assert fcntl.fcntl(fd,1034)==15;os.lseek(fd,0,os.SEEK_SET)
path=f'/proc/self/fd/{fd}'
subprocess.run(['work/7967_verify_complete_source_virtual_image',path,'work/7975_memfd_all_source_matrix_check.json',expected],pass_fds=[fd],check=True)
proof=json.load(open('work/7975_memfd_all_source_matrix_check.json'));assert proof['sources']==685 and proof['cells']==92515 and proof['raw_sha256']==expected
compressed_sha=hashlib.file_digest(source.open('rb'),'sha256').hexdigest();size=source.stat().st_size
record=dict(status='FULL_RAW_CACHE_KERNEL_SEALED_IN_BOUNDED_PARENT_AND_INHERITED_BY_NATIVE_CHILDREN',raw_sha256=expected,raw_bytes=n,seals=15,volatile=True,lifetime='Only this bounded worker and its children; no socket/proc access to unrelated processes.',durable_image=str(durable),durable_image_all_source_proof='work/7970_complete_discovery_source_image_full_RAW_check.json',old_compressed_file=str(source),old_compressed_bytes=size,old_compressed_sha256=compressed_sha)
Path('work/7975_bounded_cache_reclamation.json').write_text(json.dumps(record,indent=2)+'\n')
c.update(active_matrix_file=str(durable),active_matrix_physical_codec='complete_all_source_virtual_image',active_durable_image_file=str(durable),virtual_image_certificate='work/7970_complete_discovery_source_image_full_RAW_check.json')
cpath.write_text(json.dumps(c,indent=2)+'\n');source.unlink()
a=json.load(open('work/7972_candidate_ops.json'))
subprocess.run(['work/7972_preview_protected_source_preconditioner',path,a['file'],'/tmp/as4-research/7976_actual_source_preconditioner_preview',expected,a['raw_sha256']],pass_fds=[fd],check=True)
record.update(status='PASS_BOUNDED_IMMUTABLE_FULL_SOURCE_CACHE_ALL_RAW_NATIVE_CHECK_AND_ACTUAL_PREVIEW',seconds=time.monotonic()-start)
Path('work/7975_bounded_cache_reclamation.json').write_text(json.dumps(record,indent=2)+'\n');os.close(fd)
