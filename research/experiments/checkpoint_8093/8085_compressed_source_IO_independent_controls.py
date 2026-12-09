from pathlib import Path
import os,fcntl,gzip,hashlib,subprocess,json,sys,importlib,struct,time
sys.path.insert(0,'work');cache=importlib.import_module('8084_complete_source_compressed_cache_loader')
start=time.monotonic();cases=[];negative=[]
def run(args,fds=(),ok=True):
 p=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60)
 if ok:assert p.returncode==0,(args,p.stdout,p.stderr)
 else:assert p.returncode!=0,(args,p.stdout,p.stderr)
 return p

def fd_of_compressed_raw(raw):
 fd=cache.new_cache(len(raw))
 with os.fdopen(os.dup(fd),'wb')as output:
  subprocess.run(['zstd','-q','-9','--check','-c'],input=raw,stdout=output,check=True)
 return fd

def decoded(fd):
 with cache.alias(fd)as path:return subprocess.check_output(['zstd','-q','-f','-d','-c',path],pass_fds=[fd])
parent='/tmp/as4-research/7987_triangular_first_matrix.bin.gz'
for steps in [2,4]:
 old='/tmp/as4-research/7987_triangular_batch'+str(steps);reference=json.load(open(old+'_report.json'));prefix='/tmp/as4-research/8085_v3_compressed_unit'+str(steps)
 fd=cache.new_cache();run(['work/8083_small_pool_Gauss_compressed_output',parent,prefix,reference['input_raw_sha256'],str(steps),'32','120',f'/proc/self/fd/{fd}'],[fd])
 R=json.load(open(prefix+'_report.json'));assert R['output_raw_sha256']==reference['output_raw_sha256']and R['trace_raw_sha256']==reference['trace_raw_sha256']
 raw=decoded(fd);assert hashlib.sha256(raw).hexdigest()==R['output_raw_sha256']and len(raw)==R['output_raw_bytes']
 seal=cache.seal_and_check(fd,R['output_raw_sha256'],len(raw),'work/8085_unit'+str(steps)+'_seal')
 with cache.alias(fd)as output:run(['work/7986_codec',parent,prefix+'_trace.bin.gz',output,prefix+'_V',R['input_raw_sha256'],R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],[fd])
 os.close(fd)
 # The producer's verified compressed child has actually been deleted.
 restored=cache.new_cache();run(['work/8083_materialize_trace24_compressed',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{restored}',prefix+'_W',R['input_raw_sha256'],R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],[restored])
 assert decoded(restored)==raw;cache.seal_and_check(restored,R['output_raw_sha256'],len(raw),'work/8085_unit'+str(steps)+'_W_seal');os.close(restored)
 cases.append(dict(steps=steps,all_matrix_RAW_bytes_equal_plain_reference=True,all_trace_RAW_bytes_equal_plain_reference=True,independent_native_all_actual_output_ZZ=True,verified_compressed_child_actually_closed_then_fresh_literal_full_restoration=True,kernel_seals=seal['kernel_seals']))
 if steps==2:
  badraw=gzip.open(old+'_changed_actual_output.gz','rb').read();badtrace=gzip.open(old+'_changed_output_footer_trace.gz','rb').read();sha=hashlib.sha256(badraw).hexdigest();fd=fd_of_compressed_raw(badraw)
  with cache.alias(fd)as output:run(['work/7986_codec',parent,old+'_changed_output_footer_trace.gz',output,prefix+'_bad_coeff',R['input_raw_sha256'],hashlib.sha256(badtrace).hexdigest(),sha,'verify'],[fd],False)
  os.close(fd);negative.append('fresh_all_three_hashes_wrong_actual_output_coefficient')
  # Mutate actual source role only, and bind the fresh full output SHA in trace.
  role=bytearray(raw);role[16:20]=struct.pack('<I',5999);sha=hashlib.sha256(role).hexdigest();trace=gzip.open(prefix+'_trace.bin.gz','rb').read();assert trace.count(R['output_raw_sha256'].encode())==1
  trace=trace.replace(R['output_raw_sha256'].encode(),sha.encode());tracepath=prefix+'_wrong_role_trace.gz';Path(tracepath).write_bytes(gzip.compress(trace,mtime=0));fd=fd_of_compressed_raw(role)
  with cache.alias(fd)as output:run(['work/7986_codec',parent,tracepath,output,prefix+'_bad_role',R['input_raw_sha256'],hashlib.sha256(trace).hexdigest(),sha,'verify'],[fd],False)
  os.close(fd);negative.append('fresh_all_three_hashes_wrong_actual_source_role')
  goodfd=fd_of_compressed_raw(raw);physical=os.pread(goodfd,os.fstat(goodfd).st_size,0);os.close(goodfd)
  for label,bad in [('truncated_zstd_frame',physical[:-2]),('wrong_zstd_checksum',physical[:-1]+bytes([physical[-1]^1])),('trailing_frame',physical+physical),('trailing_garbage',physical+b'x'),('gzip_in_zstd_cache',gzip.compress(raw,mtime=0))]:
   fd=cache.new_cache();os.write(fd,bad)
   try:cache.seal_and_check(fd,R['output_raw_sha256'],len(raw),'work/8085_negative_'+label)
   except (AssertionError,subprocess.CalledProcessError):pass
   else:raise AssertionError(label)
   finally:os.close(fd)
   negative.append(label)
# Reconstruct all actual cells via each literal format, including mixed E28/G24.
base='/tmp/as4-research/8072_graph_controls';graphs=[]
for label,path in [('E28_G24',base+'_mixed_G24.json'),('G27',base+'_mixed_G27.json'),('depth10',base+'_image10.json'),('depth31',base+'_image31.json')]:
 d=json.load(open(path));before=len(list(Path('/proc/self/fd').iterdir()));fd=cache.materialize(path,d['output_raw_sha256'],d['output_RAW_bytes'],'work/8085_graph_'+label)
 raw=decoded(fd);assert hashlib.sha256(raw).hexdigest()==d['output_raw_sha256']and struct.unpack('<IIII',raw[:16])==(0x41533456,21,d['sources'],d['targets']);os.close(fd)
 assert len(list(Path('/proc/self/fd').iterdir()))==before;graphs.append(label)
# Loader admission negatives must not leak any inherited descriptor.
for label,path,deadline in [('depth32',base+'_image32.json',None),('cycle',base+'_cycle.json',None),('bad_source_count',base+'_bad_sources.json',None),('expired',base+'_image1.json',time.monotonic()-1)]:
 d=json.load(open(path));before=len(list(Path('/proc/self/fd').iterdir()))
 try:fd=cache.materialize(path,d['output_raw_sha256'],d['output_RAW_bytes'],'work/8085_negative_'+label,deadline=deadline)
 except(AssertionError,RuntimeError):pass
 else:os.close(fd);raise AssertionError(label)
 assert len(list(Path('/proc/self/fd').iterdir()))==before;negative.append(label+'_no_FD_leak')
# Wrong producer output FD states are rejected, including an empty sealed memfd.
for label in ['nonempty','sealed_empty']:
 fd=cache.new_cache()
 if label=='nonempty':os.write(fd,b'x')
 else:fcntl.fcntl(fd,1033,15)
 run(['work/8083_small_pool_Gauss_compressed_output',parent,'/tmp/as4-research/8085_reject_'+label,reference['input_raw_sha256'],'1','32','120',f'/proc/self/fd/{fd}'],[fd],False);os.close(fd);negative.append(label+'_output_FD')
report=dict(status='PASS_COMPRESSED_INHERITED_COMPLETE_SOURCE_IO_ALL_RAW_TRACE_REFERENCE_EQUAL_FULL_NATIVE_V_ACTUAL_COMPRESSED_DELETE_FRESH_W_AND_NEGATIVES',cases=cases,mixed_complete_source_graph_recovery=graphs,negative_controls=negative,physical_memfd_limit_bytes=cache.PHYSICAL_LIMIT,logical_RAW_limit_bytes=cache.LOGICAL_LIMIT,MemAvailable_reserve_bytes=2*1024**3,unchanged_math_core_and_unknown_numerator_inversion_forbidden=True,actual_large_G1_not_yet_run=True,seconds=time.monotonic()-start)
Path('work/8085_compressed_source_IO_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report),flush=True)
