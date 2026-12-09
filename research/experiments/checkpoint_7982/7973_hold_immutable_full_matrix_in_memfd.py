"""Volatile, sealed, full AS4V21 RAW cache. Durable source image is kept separately."""
from pathlib import Path
import os,fcntl,subprocess,hashlib,json,time,sys,signal,socket,array
source,manifest,expected,expected_bytes,durable=sys.argv[1:];expected_bytes=int(expected_bytes)
assert expected_bytes<2*1024**3 and Path(durable).is_file()
available=int(next(x.split()[1]for x in Path('/proc/meminfo').read_text().splitlines()if x.startswith('MemAvailable:')))*1024
assert available>expected_bytes+2*1024**3
fd=os.memfd_create('as4_complete_source_matrix',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
h=hashlib.sha256();n=0;start=time.monotonic()
p=subprocess.Popen(['zstd','-d','-c',source],stdout=subprocess.PIPE)
for b in iter(lambda:p.stdout.read(1048576),b''):
 n+=len(b);assert n<=expected_bytes;h.update(b)
 view=memoryview(b)
 while view:
  written=os.write(fd,view);assert written>0;view=view[written:]
assert p.wait()==0 and n==expected_bytes and h.hexdigest()==expected
os.lseek(fd,0,os.SEEK_SET);h2=hashlib.sha256()
for b in iter(lambda:os.read(fd,1048576),b''):h2.update(b)
assert h2.hexdigest()==expected
# Linux fcntl constants; this Python build does not export their symbolic names.
F_ADD_SEALS=1033;F_GET_SEALS=1034;ALL_IMMUTABILITY_SEALS=15
fcntl.fcntl(fd,F_ADD_SEALS,ALL_IMMUTABILITY_SEALS)
assert fcntl.fcntl(fd,F_GET_SEALS)==ALL_IMMUTABILITY_SEALS
os.lseek(fd,0,os.SEEK_SET);path=f'/proc/{os.getpid()}/fd/{fd}'
assert Path(path).stat().st_size==n
sockpath='/tmp/as4-research/7973_complete_source_cache.sock'
assert not Path(sockpath).exists()
server=socket.socket(socket.AF_UNIX,socket.SOCK_STREAM);server.bind(sockpath);os.chmod(sockpath,0o600);server.listen(4)
m=dict(status='PASS_FULL_RAW_SHA_TWO_READS_KERNEL_IMMUTABLE_SEALED_MEMFD_VOLATILE_CACHE',cache_socket=sockpath,pid=os.getpid(),fd=fd,raw_bytes=n,raw_sha256=expected,seals=15,volatile=True,source_zstd=source,durable_complete_image=durable,rebuild='Rebuild logical matrix with 7967/7968 from retained full base and traces, then restart this holder; never rely on this process after environment restart.',seconds=time.monotonic()-start)
tmp=Path(manifest+'.incomplete');tmp.write_text(json.dumps(m,indent=2)+'\n');os.replace(tmp,manifest)
while True:
 connection,_=server.accept()
 with connection:connection.sendmsg([b'AS4_FULL_RAW'],[(socket.SOL_SOCKET,socket.SCM_RIGHTS,array.array('i',[fd]))])
