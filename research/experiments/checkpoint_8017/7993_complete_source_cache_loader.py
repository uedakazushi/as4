"""Bounded, inherited full source RAW caches from durable verified source images."""
from pathlib import Path
import os,fcntl,json,hashlib,subprocess,gzip
def seal_and_check(fd,sha,n):
 assert 0<n<2*1024**3 and os.fstat(fd).st_size==n
 os.lseek(fd,0,os.SEEK_SET);h=hashlib.sha256()
 for b in iter(lambda:os.read(fd,1048576),b''):h.update(b)
 assert h.hexdigest()==sha
 fcntl.fcntl(fd,1033,15);assert fcntl.fcntl(fd,1034)==15;os.lseek(fd,0,os.SEEK_SET)
def new_cache(n):
 available=int(next(x.split()[1]for x in Path('/proc/meminfo').read_text().splitlines()if x.startswith('MemAvailable:')))*1024
 assert n<2*1024**3 and available>n+2*1024**3
 return os.memfd_create('as4_complete_source_image',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
def materialize(image,expected,n,logprefix,depth=0):
 assert depth<10
 if image.endswith('.zst')or image.endswith('.bin.gz'):
  fd=new_cache(n);h=hashlib.sha256();written=0
  try:
   if image.endswith('.zst'):p=subprocess.Popen(['zstd','-d','-c',image],stdout=subprocess.PIPE);source=p.stdout
   else:p=None;source=gzip.open(image,'rb')
   with source:
    for b in iter(lambda:source.read(1048576),b''):
     h.update(b);written+=len(b);assert written<=n;view=memoryview(b)
     while view:
      z=os.write(fd,view);assert z>0;view=view[z:]
   assert (p is None or p.wait()==0)and h.hexdigest()==expected and written==n
   seal_and_check(fd,expected,n);return fd
  except BaseException:os.close(fd);raise
 if image.endswith('.vinput'):
  fd=new_cache(n)
  try:
   with open(logprefix+'.txt','w')as f:
    subprocess.run(['work/7967_verify_complete_source_virtual_image',image,logprefix+'.json',expected,f'/proc/self/fd/{fd}'],pass_fds=[fd],check=True,stdout=f,stderr=subprocess.STDOUT,timeout=300)
   seal_and_check(fd,expected,n);return fd
  except BaseException:os.close(fd);raise
 d=json.loads(Path(image).read_text());assert d['kind']in ['protected_source_E_complete_image','literal_unit_trace24_complete_image','literal_multi_source_trace27_complete_image'] and d['output_raw_sha256']==expected and d['output_RAW_bytes']==n
 parent=materialize(d['parent_image'],d['input_raw_sha256'],d['input_RAW_bytes'],logprefix+'_parent',depth+1)
 fd=new_cache(n)
 try:
  with open(logprefix+'.txt','w')as f:
   if d['kind']=='protected_source_E_complete_image':
    args=['work/7989_materialize_E_raw',f'/proc/self/fd/{parent}',d['literal_ops_file'],f'/proc/self/fd/{fd}',d['input_raw_sha256'],d['literal_ops_raw_sha256'],expected,logprefix+'.json']
   elif d['kind']=='literal_unit_trace24_complete_image':
    args=['work/7995_materialize_trace24_RAW',f'/proc/self/fd/{parent}',d['literal_trace_file'],f'/proc/self/fd/{fd}',logprefix,d['input_raw_sha256'],d['literal_trace_raw_sha256'],expected,'restore']
   else:
    args=['work/8006_native',f'/proc/self/fd/{parent}',d['literal_trace_file'],f'/proc/self/fd/{fd}',logprefix,d['input_raw_sha256'],d['literal_trace_raw_sha256'],expected,'restore']
   subprocess.run(args,pass_fds=[parent,fd],check=True,stdout=f,stderr=subprocess.STDOUT,timeout=300)
  seal_and_check(fd,expected,n);return fd
 except BaseException:os.close(fd);raise
 finally:os.close(parent)
if __name__=='__main__':
 c=json.load(open('work/7937_discovery_S21_branch_chain.json'));a=c['cycles'][-1];assert a['literal_trace_magic']=='AS4E'
 R=json.load(open(a['producer_certificate']));assert R['output_raw_sha256']==c['active_raw_sha256']
 d=dict(kind='protected_source_E_complete_image',parent_image=a['input_matrix_file'],input_raw_sha256=a['input_raw_sha256'],input_RAW_bytes=1366375484,literal_ops_file='work/7976_actual_source_preconditioner_preview_accepted_ops.bin.gz',literal_ops_raw_sha256=a['literal_trace_raw_sha256'],output_raw_sha256=a['output_raw_sha256'],output_RAW_bytes=R['output_RAW_bytes'],sources=685,targets=3,all_source_and_target_rows_retained=True,actual_full_output_verification=a['literal_replay_certificate'],actual_deleted_output_restoration=a['literal_restore_certificate'])
 Path('work/7993_source_E01_complete_source_image.json').write_text(json.dumps(d,indent=2)+'\n')
