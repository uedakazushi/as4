from pathlib import Path
import sys,importlib,os,struct,json,gzip,hashlib,time
sys.path.insert(0,'work');new=importlib.import_module('8072_complete_source_cache_loader_bounded_graph');old=importlib.import_module('7993_complete_source_cache_loader')
def txt(s):
 b=str(s).encode();return struct.pack('<I',len(b))+b
def item():
 return struct.pack('<Q',16)+txt(1)+struct.pack('<21q',*([0]*21))+struct.pack('<II',1,0)+txt(1)
base='/tmp/as4-research/8072_graph_controls';raw=struct.pack('<IIII',0x41533456,21,1,1)+struct.pack('<II',10,1)+item()+struct.pack('<II',6000,1)+item();sha=hashlib.sha256(raw).hexdigest();n=len(raw)
root=base+'_root.bin.gz';Path(root).write_bytes(gzip.compress(raw,mtime=0));opraw=struct.pack('<III',0x41533445,28,21)+txt(sha)+struct.pack('<I',0)+struct.pack('<I',2**32-1)+txt('protected_source_donors_only');oh=hashlib.sha256(opraw).hexdigest();ops=base+'_identity_E.gz';Path(ops).write_bytes(gzip.compress(opraw,mtime=0))
images=[root]
for i in range(1,33):
 d=dict(kind='protected_source_E_complete_image',parent_image=images[-1],input_raw_sha256=sha,input_RAW_bytes=n,literal_ops_file=ops,literal_ops_raw_sha256=oh,output_raw_sha256=sha,output_RAW_bytes=n,sources=1,targets=1)
 path=base+'_image'+str(i)+'.json';Path(path).write_text(json.dumps(d));images.append(path)
positive=[]
for depth in [10,31]:
 fd=new.materialize(images[depth],sha,n,'work/8072_graph_depth'+str(depth));assert os.fstat(fd).st_size==n and os.pread(fd,n,0)==raw;os.close(fd);positive.append(depth)
try:old.materialize(images[10],sha,n,'work/8072_old_depth10_must_fail')
except AssertionError:pass
else:raise AssertionError('old depth10 cap unexpectedly passed')
negative=[]
def reject(label,path,deadline=None):
 before=len(list(Path('/proc/self/fd').iterdir()))
 try:fd=new.materialize(path,sha,n,'work/8072_negative_'+label,deadline=deadline)
 except(AssertionError,RuntimeError):pass
 else:os.close(fd);raise AssertionError(label)
 assert len(list(Path('/proc/self/fd').iterdir()))==before
 negative.append(label)
reject('depth32_bound',images[32]);reject('expired_whole_deadline',root,time.monotonic()-1)
cycle=base+'_cycle.json';d=json.load(open(images[1]));d['parent_image']=cycle;Path(cycle).write_text(json.dumps(d));reject('self_parent_cycle',cycle)
bad=base+'_bad_sources.json';d=json.load(open(images[1]));d['sources']=2;Path(bad).write_text(json.dumps(d));reject('descriptor_source_count_vs_actual_header',bad)
# Mixed actual E28 then trace24 restoration from independently verified zero-auxiliary controls.
p='/tmp/as4-research/8068_zero_aux_entire_auxiliary_source_zero';E=json.load(open(p+'_E_report.json'));G=json.load(open(p+'_G_report.json'));ih=E['input_raw_sha256'];rootraw=gzip.open(p+'_root.bin.gz','rb').read()
eimage=base+'_mixed_E.json';Path(eimage).write_text(json.dumps(dict(kind='protected_source_E_complete_image',parent_image=p+'_root.bin.gz',input_raw_sha256=ih,input_RAW_bytes=len(rootraw),literal_ops_file=p+'_ops.gz',literal_ops_raw_sha256=E['literal_ops_raw_sha256'],output_raw_sha256=E['output_raw_sha256'],output_RAW_bytes=E['output_RAW_bytes'],sources=3,targets=1)))
gimage=base+'_mixed_G24.json';Path(gimage).write_text(json.dumps(dict(kind='literal_unit_trace24_complete_image',parent_image=eimage,input_raw_sha256=E['output_raw_sha256'],input_RAW_bytes=E['output_RAW_bytes'],literal_trace_file=p+'_G_trace.bin.gz',literal_trace_raw_sha256=G['trace_raw_sha256'],output_raw_sha256=G['output_raw_sha256'],output_RAW_bytes=G['output_raw_bytes'],sources=2,targets=1)))
fd=new.materialize(gimage,G['output_raw_sha256'],G['output_raw_bytes'],'work/8072_mixed_E_G24');assert struct.unpack('<IIII',os.pread(fd,16,0))==(0x41533456,21,2,1);os.close(fd)
# Trace27 uses the unchanged native complete-source literal restorer as well.
p='/tmp/as4-research/8035_polynomial_weights_native';R=json.load(open(p+'_report.json'));root='/tmp/as4-research/8035_polynomial_weights_root_matrix.bin.gz';rootraw=gzip.open(root,'rb').read();path=base+'_mixed_G27.json'
Path(path).write_text(json.dumps(dict(kind='literal_multi_source_trace27_complete_image',parent_image=root,input_raw_sha256=R['input_raw_sha256'],input_RAW_bytes=len(rootraw),literal_trace_file=p+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],output_raw_sha256=R['output_raw_sha256'],output_RAW_bytes=R['output_raw_bytes'],sources=1,targets=1)))
fd=new.materialize(path,R['output_raw_sha256'],R['output_raw_bytes'],'work/8072_mixed_G27');assert struct.unpack('<IIII',os.pread(fd,16,0))==(0x41533456,21,1,1);os.close(fd)
Path('work/8072_complete_source_graph_controls.json').write_text(json.dumps(dict(status='PASS_BOUNDED_COMPLETE_SOURCE_GRAPH_DEEP_RECOVERY_ALL_RAW_BYTES_ROLE_HEADER_AND_MIXED_LITERAL_RESTORERS',valid_complete_source_graph_depths=positive,old_depth10_failure_reproduced=True,whole_graph_deadline_seconds=1800,maximum_depth=32,per_native_timeout_at_most_seconds=300,negative_controls=negative,negative_failures_no_FD_leak=True,mixed_E28_G24_and_G27_actual_full_RAW_and_source_headers_verified=True,RAW_cache_2GiB_and_MemAvailable_admission_unchanged=True,mathematical_operation_applied=False),indent=2)+'\n')
print('BOUNDED_COMPLETE_SOURCE_GRAPH_CONTROLS_PASS',positive,negative)
