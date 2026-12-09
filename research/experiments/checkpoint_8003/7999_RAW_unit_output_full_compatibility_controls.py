from pathlib import Path
import os,fcntl,gzip,hashlib,subprocess,json
cases=[]
parent='/tmp/as4-research/7987_triangular_first_matrix.bin.gz'
for steps in [2,4]:
 old='/tmp/as4-research/7987_triangular_batch'+str(steps);reference=json.load(open(old+'_report.json'));prefix='/tmp/as4-research/7999_RAW_unit'+str(steps)
 fd=os.memfd_create('as4_RAW_Gauss_control',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 args=['work/7997_raw_unit_producer',parent,prefix,reference['input_raw_sha256'],str(steps),'32','120',f'/proc/self/fd/{fd}']
 q=subprocess.run(args,pass_fds=[fd],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
 R=json.load(open(prefix+'_report.json'));assert R['output_raw_sha256']==reference['output_raw_sha256'] and R['trace_raw_sha256']==reference['trace_raw_sha256']
 os.lseek(fd,0,os.SEEK_SET);raw=os.read(fd,1048576);assert hashlib.sha256(raw).hexdigest()==R['output_raw_sha256'];fcntl.fcntl(fd,1033,15)
 q=subprocess.run(['work/7986_codec',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_literal_replay',R['input_raw_sha256'],R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],pass_fds=[fd],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
 os.close(fd)
 # The verified RAW child is actually gone; restore from input and literal trace.
 fd=os.memfd_create('as4_RAW_Gauss_restore',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 q=subprocess.run(['work/7995_materialize_trace24_RAW',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_literal_RAW_restore',R['input_raw_sha256'],R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],pass_fds=[fd],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
 os.lseek(fd,0,os.SEEK_SET);restored=os.read(fd,1048576);assert restored==raw;os.close(fd)
 cases.append(dict(steps=steps,matrix_RAW_identical_to_legacy=True,trace_RAW_identical_to_legacy=True,all_actual_RAW_output_native_replay=True,actual_RAW_child_deleted_and_restored=True))
 # Independently prepared old all-three-fresh-hash output corruption must also fail as RAW.
 if steps==2:
  out=old+'_changed_actual_output.gz';trace=old+'_changed_output_footer_trace.gz';bad=gzip.open(out,'rb').read();t=gzip.open(trace,'rb').read();fd=os.memfd_create('as4_bad_RAW',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);os.write(fd,bad)
  q=subprocess.run(['work/7986_codec',parent,trace,f'/proc/self/fd/{fd}',prefix+'_bad_output',R['input_raw_sha256'],hashlib.sha256(t).hexdigest(),hashlib.sha256(bad).hexdigest(),'verify'],pass_fds=[fd],capture_output=True,text=True);assert q.returncode!=0;os.close(fd)
Path('work/7999_RAW_unit_output_independent_compatibility.json').write_text(json.dumps(dict(status='PASS_RAW_MEMORY_OUTPUT_BYTE_IDENTICAL_ARITHMETIC_TRACE_AND_FULL_NATIVE_REPLAY_ACTUAL_DELETE_RESTORE',cases=cases,fresh_three_hash_wrong_actual_RAW_output_rejected=True,reference_sympy_checks=[82,68],actual_research_RAW_unit_not_yet_run=True),indent=2)+'\n')
print('RAW_UNIT_OUTPUT_COMPATIBILITY_PASS',cases)
