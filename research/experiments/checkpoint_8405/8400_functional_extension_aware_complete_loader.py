"""Bounded complete-source zstd memfd images; all logical RAW bytes are verified.
No arithmetic changes, target-only substitution, other-process FDs or IPC server.
"""
from pathlib import Path
from contextlib import contextmanager
import os,fcntl,json,hashlib,subprocess,gzip,time,struct,tempfile,importlib,sys
PHYSICAL_LIMIT=1536*1024**2
LOGICAL_LIMIT=4*1024**3
@contextmanager
def alias(fd):
 assert isinstance(fd,int)and os.fstat(fd).st_size>0
 with tempfile.TemporaryDirectory(prefix='as4_owned_compressed_input_',dir='/tmp/as4-research')as directory:
  path=str(Path(directory)/'matrix.bin.zst');os.symlink(f'/proc/self/fd/{fd}',path)
  yield path

def new_cache(n=0):
 assert 0<=n<=LOGICAL_LIMIT
 available=int(next(x.split()[1]for x in Path('/proc/meminfo').read_text().splitlines()if x.startswith('MemAvailable:')))*1024
 assert available>PHYSICAL_LIMIT+2*1024**3,'compressed physical memfd plus 2GiB memory reserve'
 return os.memfd_create('as4_complete_compressed_source_image',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)

def seal_and_check(fd,sha,n,logprefix,meta=None,deadline=None):
 assert 16<=n<=LOGICAL_LIMIT and 0<os.fstat(fd).st_size<=PHYSICAL_LIMIT
 assert os.pread(fd,4,0)==b'\x28\xb5\x2f\xfd','compressed source cache must be zstd'
 if deadline is None:deadline=time.monotonic()+300
 with alias(fd)as path,open(logprefix+'.txt','w')as log:
  subprocess.run(['work/8111_verify_compressed_full_RAW_logical4',path,sha,str(n),logprefix+'.json'],pass_fds=[fd],check=True,stdout=log,stderr=subprocess.STDOUT,timeout=min(300,max(0.01,deadline-time.monotonic())))
 report=json.load(open(logprefix+'.json'))
 if meta is not None:assert report['sources']==meta['sources']and report['targets']==meta['targets'],'compressed descriptor/header source-target counts'
 os.lseek(fd,0,os.SEEK_SET);h=hashlib.sha256()
 for block in iter(lambda:os.read(fd,1048576),b''):h.update(block)
 if time.monotonic()>deadline:raise RuntimeError('compressed complete source whole deadline')
 fcntl.fcntl(fd,1033,15);assert fcntl.fcntl(fd,1034)==15
 os.lseek(fd,0,os.SEEK_SET)
 report.update(compressed_bytes=os.fstat(fd).st_size,compressed_sha256=h.hexdigest(),kernel_seals=15)
 return report

def _write(fd,block):
 assert os.fstat(fd).st_size+len(block)<=PHYSICAL_LIMIT
 view=memoryview(block)
 while view:
  n=os.write(fd,view);assert n>0;view=view[n:]

def from_RAW_fd(rawfd,expected,n,logprefix,deadline=None):
 """Lossless I/O conversion only; caller retains its own original RAW descriptor."""
 if deadline is None:deadline=time.monotonic()+300
 fd=new_cache(n);os.lseek(rawfd,0,os.SEEK_SET)
 try:
  # Output is the owned memfd itself. No filesystem RAW or compressed duplicate.
  with os.fdopen(os.dup(fd),'wb')as output:
   p=subprocess.Popen(['zstd','-9','--long=27','--check','--single-thread','-c'],stdin=subprocess.PIPE,stdout=output)
   try:
    for block in iter(lambda:os.read(rawfd,1048576),b''):
     if time.monotonic()>deadline or os.fstat(fd).st_size>PHYSICAL_LIMIT:raise RuntimeError('compressed conversion bounded resource guard')
     p.stdin.write(block)
    p.stdin.close();assert p.wait(timeout=max(.01,deadline-time.monotonic()))==0
   except BaseException:
    p.kill();p.wait();raise
  report=seal_and_check(fd,expected,n,logprefix,deadline=deadline)
  return fd,report
 except BaseException:os.close(fd);raise

def materialize_subset_root(d,expected,n,logprefix,deadline,depth=0):
 assert d['output_raw_sha256']==expected and d['output_RAW_bytes']==n and d['sources']>0
 fullfd=None;fd=None
 try:
  hint=d.get('verified_full_parent_physical_cache')
  if hint and Path(hint).is_file():
   parent=hint
   context=None
  else:
   fullfd=materialize(d['full_parent_image'],d['full_parent_raw_sha256'],d['full_parent_RAW_bytes'],logprefix+'_full_parent',depth+1,deadline)
   context=alias(fullfd);parent=context.__enter__()
  fd=new_cache(n)
  with open(logprefix+'_subset_restore.txt','w')as log:
   subprocess.run(['work/8118_verify_restore_candidate_source_subset',parent,d['source_list_file'],f'/proc/self/fd/{fd}',logprefix+'_subset_restore',d['full_parent_raw_sha256'],d['source_list_raw_sha256'],expected,'restore'],pass_fds=([fd,fullfd]if fullfd is not None else[fd]),check=True,stdout=log,stderr=subprocess.STDOUT,timeout=min(330,max(.01,deadline-time.monotonic())))
  seal_and_check(fd,expected,n,logprefix,meta=d,deadline=deadline)
  result=fd;fd=None;return result
 finally:
  if fd is not None:os.close(fd)
  if fullfd is not None:
   context.__exit__(None,None,None);os.close(fullfd)

def materialize(image,expected,n,logprefix,depth=0,deadline=None):
 if deadline is None:deadline=time.monotonic()+1800
 if depth>=32:raise RuntimeError('compressed source graph depth32 bound or cycle')
 if time.monotonic()>deadline:raise RuntimeError('compressed source graph whole deadline')
 assert 16<=n<=LOGICAL_LIMIT
 if image.endswith('.zst'):
  fd=new_cache(n)
  try:
   with open(image,'rb')as source:
    for block in iter(lambda:source.read(1048576),b''):
     if time.monotonic()>deadline:raise RuntimeError('compressed physical source deadline')
     _write(fd,block)
   seal_and_check(fd,expected,n,logprefix,deadline=deadline);return fd
  except BaseException:os.close(fd);raise
 if image.endswith('.bin.gz')or image.endswith('.vinput'):
  sys.path.insert(0,'work');old=importlib.import_module('8072_complete_source_cache_loader_bounded_graph')
  rawfd=old.materialize(image,expected,n,logprefix+'_old_RAW',deadline=deadline)
  try:fd,_=from_RAW_fd(rawfd,expected,n,logprefix,deadline)
  finally:os.close(rawfd)
  return fd
 d=json.loads(Path(image).read_text())
 if d['kind']=='source_subset_candidate_root':return materialize_subset_root(d,expected,n,logprefix,deadline,depth)
 assert d['kind']in ['protected_source_E_complete_image','literal_unit_trace24_complete_image','literal_multi_source_trace27_complete_image','functional_row_extension36_complete_image']and d['output_raw_sha256']==expected and d['output_RAW_bytes']==n
 parent_image=d['parent_image'];hint=d.get('verified_parent_physical_cache')
 if hint and Path(hint).is_file():parent_image=hint
 parent=materialize(parent_image,d['input_raw_sha256'],d['input_RAW_bytes'],logprefix+'_parent',depth+1,deadline)
 try:fd=new_cache(n)
 except BaseException:os.close(parent);raise
 try:
  with alias(parent)as parentpath,open(logprefix+'_restore.txt','w')as log:
   if d['kind']=='functional_row_extension36_complete_image':args=['work/8397_extension_V_W',parentpath,d['literal_trace_file'],f'/proc/self/fd/{fd}',logprefix+'_restore',d['input_raw_sha256'],d['literal_trace_raw_sha256'],expected,'restore']
   elif d['kind']=='protected_source_E_complete_image':args=['work/8111_materialize_E28_compressed_logical4',parentpath,d['literal_ops_file'],f'/proc/self/fd/{fd}',d['input_raw_sha256'],d['literal_ops_raw_sha256'],expected,logprefix+'_restore.json']
   else:
    exe='work/8111_materialize_trace24_compressed_logical4'if d['kind']=='literal_unit_trace24_complete_image'else'work/8111_materialize_trace27_compressed_logical4'
    if d['kind']=='literal_multi_source_trace27_complete_image'and d.get('allows_zero_initial_pivot_entry',False):exe='work/8328_zero_aux_trace27_compressed_restore'
    args=[exe,parentpath,d['literal_trace_file'],f'/proc/self/fd/{fd}',logprefix+'_restore',d['input_raw_sha256'],d['literal_trace_raw_sha256'],expected,'restore']
   subprocess.run(args,pass_fds=[parent,fd],check=True,stdout=log,stderr=subprocess.STDOUT,timeout=min(300,max(.01,deadline-time.monotonic())))
  seal_and_check(fd,expected,n,logprefix,meta=d,deadline=deadline);return fd
 except BaseException:os.close(fd);raise
 finally:os.close(parent)
