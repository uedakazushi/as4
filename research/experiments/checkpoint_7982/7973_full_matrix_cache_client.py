from pathlib import Path
import array,socket,os,fcntl,json,contextlib
@contextlib.contextmanager
def matrix_cache(manifest='work/7973_full_matrix_memfd_cache.json'):
 m=json.loads(Path(manifest).read_text())
 with socket.socket(socket.AF_UNIX,socket.SOCK_STREAM)as sock:
  sock.connect(m['cache_socket'])
  data,anc,flags,address=sock.recvmsg(64,socket.CMSG_SPACE(array.array('i').itemsize))
 assert data==b'AS4_FULL_RAW' and not(flags&socket.MSG_CTRUNC)
 fds=array.array('i')
 for level,typ,payload in anc:
  if level==socket.SOL_SOCKET and typ==socket.SCM_RIGHTS:fds.frombytes(payload[:len(payload)//fds.itemsize*fds.itemsize])
 assert len(fds)==1
 fd=fds[0]
 try:
  assert fcntl.fcntl(fd,1034)==15 and os.fstat(fd).st_size==m['raw_bytes']
  yield f'/proc/self/fd/{fd}',fd,m
 finally:os.close(fd)
