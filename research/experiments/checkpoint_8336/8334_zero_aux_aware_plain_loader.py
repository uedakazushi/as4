"""Bounded, inherited full source RAW caches from durable verified source images."""
from pathlib import Path
import os,fcntl,json,hashlib,subprocess,gzip,time,struct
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
def checked_return(fd,deadline,meta=None):
 if time.monotonic()>deadline:raise RuntimeError('complete source graph whole-time deadline')
 magic,version,ns,nt=struct.unpack('<IIII',os.pread(fd,16,0))
 assert magic==0x41533456 and version==21 and nt>0
 if meta is not None:assert ns==meta['sources']and nt==meta['targets'],'complete source descriptor/header role-count mismatch'
 return fd

def materialize(image,expected,n,logprefix,depth=0,deadline=None):
 if deadline is None:deadline=time.monotonic()+1800
 if depth>=32:raise RuntimeError('complete source graph depth32 bound or cycle')
 if time.monotonic()>deadline:raise RuntimeError('complete source graph whole-time deadline')
 if image.endswith('.zst')or image.endswith('.bin.gz'):
  fd=new_cache(n);h=hashlib.sha256();written=0;p=None
  try:
   if image.endswith('.zst'):p=subprocess.Popen(['zstd','-d','-c',image],stdout=subprocess.PIPE);source=p.stdout
   else:p=None;source=gzip.open(image,'rb')
   with source:
    for b in iter(lambda:source.read(1048576),b''):
     if time.monotonic()>deadline:raise RuntimeError('physical source cache deadline')
     h.update(b);written+=len(b);assert written<=n;view=memoryview(b)
     while view:
      z=os.write(fd,view);assert z>0;view=view[z:]
   assert (p is None or p.wait()==0)and h.hexdigest()==expected and written==n
   seal_and_check(fd,expected,n);return checked_return(fd,deadline)
  except BaseException:
   os.close(fd)
   if p is not None and p.poll()is None:p.kill();p.wait()
   raise
 if image.endswith('.vinput'):
  fd=new_cache(n)
  try:
   with open(logprefix+'.txt','w')as f:
    subprocess.run(['work/7967_verify_complete_source_virtual_image',image,logprefix+'.json',expected,f'/proc/self/fd/{fd}'],pass_fds=[fd],check=True,stdout=f,stderr=subprocess.STDOUT,timeout=min(300,max(0.01,deadline-time.monotonic())))
   seal_and_check(fd,expected,n);return checked_return(fd,deadline)
  except BaseException:os.close(fd);raise
 d=json.loads(Path(image).read_text());assert d['kind']in ['protected_source_E_complete_image','literal_unit_trace24_complete_image','literal_multi_source_trace27_complete_image'] and d['output_raw_sha256']==expected and d['output_RAW_bytes']==n
 parent=materialize(d['parent_image'],d['input_raw_sha256'],d['input_RAW_bytes'],logprefix+'_parent',depth+1,deadline)
 try:fd=new_cache(n)
 except BaseException:os.close(parent);raise
 try:
  with open(logprefix+'.txt','w')as f:
   if d['kind']=='protected_source_E_complete_image':
    args=['work/7989_materialize_E_raw',f'/proc/self/fd/{parent}',d['literal_ops_file'],f'/proc/self/fd/{fd}',d['input_raw_sha256'],d['literal_ops_raw_sha256'],expected,logprefix+'.json']
   elif d['kind']=='literal_unit_trace24_complete_image':
    args=['work/7995_materialize_trace24_RAW',f'/proc/self/fd/{parent}',d['literal_trace_file'],f'/proc/self/fd/{fd}',logprefix,d['input_raw_sha256'],d['literal_trace_raw_sha256'],expected,'restore']
   else:
    args=[('work/8328_zero_aux_trace27_RAW_restore'if d.get('allows_zero_initial_pivot_entry',False)else'work/8006_native'),f'/proc/self/fd/{parent}',d['literal_trace_file'],f'/proc/self/fd/{fd}',logprefix,d['input_raw_sha256'],d['literal_trace_raw_sha256'],expected,'restore']
   subprocess.run(args,pass_fds=[parent,fd],check=True,stdout=f,stderr=subprocess.STDOUT,timeout=min(300,max(0.01,deadline-time.monotonic())))
  seal_and_check(fd,expected,n);return checked_return(fd,deadline,d)
 except BaseException:os.close(fd);raise
 finally:os.close(parent)

# A plain child can descend from compressed ancestors larger than 2 GiB.
# Restore the complete graph with the 4 GiB compressed backend, then stream only
# the bounded final child into this process's own RAW descriptor.
_physical_materialize=materialize
def materialize(image,expected,n,logprefix,depth=0,deadline=None):
 if deadline is None:deadline=time.monotonic()+1800
 if image.endswith(('.zst','.bin.gz','.vinput')):return _physical_materialize(image,expected,n,logprefix,depth,deadline)
 import importlib
 comp=importlib.import_module('8334_zero_aux_aware_nested_compressed_loader')
 packed=comp.materialize(image,expected,n,logprefix+'_complete_compressed',depth,deadline);fd=None
 try:
  fd=new_cache(n);h=hashlib.sha256();written=0
  with comp.alias(packed)as path:
   p=subprocess.Popen(['zstd','-q','-f','-d','-c',path],stdout=subprocess.PIPE,stderr=subprocess.PIPE,pass_fds=[packed])
   try:
    for block in iter(lambda:p.stdout.read(1048576),b''):
     if time.monotonic()>deadline:raise RuntimeError('complete compressed to plain deadline')
     written+=len(block);assert written<=n;h.update(block);view=memoryview(block)
     while view:
      z=os.write(fd,view);assert z>0;view=view[z:]
    assert p.wait(timeout=max(.01,deadline-time.monotonic()))==0
   except BaseException:
    if p.poll()is None:p.kill();p.wait()
    raise
  assert written==n and h.hexdigest()==expected;seal_and_check(fd,expected,n);result=checked_return(fd,deadline);fd=None;return result
 finally:
  os.close(packed)
  if fd is not None:os.close(fd)
