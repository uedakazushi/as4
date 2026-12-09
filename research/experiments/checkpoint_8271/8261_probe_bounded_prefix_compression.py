from pathlib import Path
import os,subprocess,json,hashlib,gzip,time,resource,shutil
assert json.load(open('work/8260_canonical_prefix_diagnostic_certificate.json'))['status'].startswith('PASS_')
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));forecast=json.load(open('work/8252_after_source_batch01_unit9_count_outcome.json'));assert c['active_raw_sha256']==forecast['input_raw_sha256']
trace='work/8252_after_source_batch01_unit9_count_trace.bin.gz';assert hashlib.sha256(gzip.open(trace,'rb').read()).hexdigest()==forecast['literal_trace_raw_sha256']
fd=os.memfd_create('as4_owned_diagnostic_canonical_prefix',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);start=time.monotonic()
def limits():
 resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2));resource.setrlimit(resource.RLIMIT_CPU,(180,180));resource.setrlimit(resource.RLIMIT_FSIZE,(512*1024**2,512*1024**2))
with open('work/8261_prefix_generation_run.txt','w')as log:
 p=subprocess.run(['work/8260_native',c['active_matrix_file'],trace,f'/proc/self/fd/{fd}','work/8261_INCOMPLETE_diagnostic_prefix',c['active_raw_sha256'],forecast['literal_trace_raw_sha256'],forecast['output_raw_sha256'],'restore'],pass_fds=[fd],stdout=log,stderr=subprocess.STDOUT,timeout=200,preexec_fn=limits)
assert p.returncode!=0 and 'DIAGNOSTIC_PREFIX_COMPLETE_NOT_A_MATRIX'in Path('work/8261_prefix_generation_run.txt').read_text()
n=os.fstat(fd).st_size;assert n==256*1024**2
def hashfd(f):
 os.lseek(f,0,os.SEEK_SET);h=hashlib.sha256()
 for b in iter(lambda:os.read(f,1048576),b''):h.update(b)
 return h.hexdigest()
rawsha=hashfd(fd);results=[];generation=time.monotonic()-start
for level,window in [(9,27),(9,28),(11,27),(11,28),(15,27)]:
 enc=os.memfd_create('as4_owned_compression_probe',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);log=f'work/8261_zstd_level{level}_window{window}_usage.txt';os.lseek(fd,0,os.SEEK_SET);started=time.monotonic()
 with open('work/8261_codec_probe_stderr.txt','a')as err:
  q=subprocess.Popen(['zstd','-q','-'+str(level),'--long='+str(window),'--check','--single-thread','-c'],stdin=fd,stdout=enc,stderr=err,preexec_fn=limits)
  while True:
   pid,status,usage=os.wait4(q.pid,os.WNOHANG)
   if pid:break
   if time.monotonic()-started>100:
    q.kill();os.wait4(q.pid,0);raise RuntimeError('bounded codec probe 100sec')
   time.sleep(.1)
  q.returncode=os.waitstatus_to_exitcode(status)
 assert q.returncode==0
 Path(log).write_text(str(usage.ru_maxrss)+' '+str(time.monotonic()-started)+'\n')
 packed=os.fstat(enc).st_size;packedsha=hashfd(enc);os.lseek(enc,0,os.SEEK_SET)
 d=subprocess.Popen(['zstd','-q','-d','-c','--long=28'],stdin=enc,stdout=subprocess.PIPE,stderr=subprocess.PIPE,preexec_fn=limits)
 h=hashlib.sha256();total=0
 for block in iter(lambda:d.stdout.read(1048576),b''):total+=len(block);h.update(block)
 assert d.wait(timeout=30)==0 and total==n and h.hexdigest()==rawsha
 rss,seconds=Path(log).read_text().split();result=dict(level=level,window_log=window,compressed_bytes=packed,compressed_sha256=packedsha,encoder_peak_RSS_KiB=int(rss),encoder_seconds=float(seconds),decode_all_prefix_bytes_and_SHA_verified=True,wall_seconds_including_decode=time.monotonic()-started);results.append(result);os.close(enc)
 Path('work/8261_bounded_prefix_compression_diagnostic.json').write_text(json.dumps(dict(status='DIAGNOSTIC_COMPRESSION_OF_BOUNDED_CANONICAL_PREFIX_NOT_A_MATRIX_OR_MODULE_PROOF',input_raw_sha256=c['active_raw_sha256'],source_complete_image=c['active_durable_image_file'],literal_trace_raw_sha256=forecast['literal_trace_raw_sha256'],prefix_RAW_bytes=n,prefix_RAW_sha256=rawsha,generation_seconds=generation,full_matrix_or_membership_proof_claimed=False,results=results),indent=2)+'\n')
 print('BOUNDED_PREFIX_CODEC_MEASURED',level,window,packed,int(rss),float(seconds),flush=True)
os.close(fd)
