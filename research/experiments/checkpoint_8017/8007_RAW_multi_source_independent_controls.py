from pathlib import Path
import os,fcntl,gzip,hashlib,json,subprocess,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
base='/tmp/as4-research/8007_RAW_multi';old='/tmp/as4-research/7959_codec_multi_source_v2';cases=[];checks=0;negative=[]
for count in [1,2,3]:
 prefix=base+'_'+str(count)
 parent=old+('_input.gz'if count==2 else'_extra'+str(count)+'_input.gz')
 scalar=old+('_donors.gz'if count==2 else'_extra'+str(count)+'_scalars.gz')
 refprefix=old if count==2 else old+'_extra'+str(count)
 ref=json.load(open(refprefix+'_report.json'));ih=ref['input_raw_sha256'];sh=hashlib.sha256(gzip.open(scalar,'rb').read()).hexdigest()
 fd=os.memfd_create('as4_multi_RAW_output',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 q=subprocess.run(['work/8005_native',parent,scalar,prefix,ih,sh,'10','16',f'/proc/self/fd/{fd}'],pass_fds=[fd],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
 R=json.load(open(prefix+'_report.json'));assert R['output_raw_sha256']==ref['output_raw_sha256']and R['trace_raw_sha256']==ref['trace_raw_sha256']
 os.lseek(fd,0,os.SEEK_SET);raw=b''
 for z in iter(lambda:os.read(fd,1048576),b''):raw+=z
 assert hashlib.sha256(raw).hexdigest()==R['output_raw_sha256'];fcntl.fcntl(fd,1033,15)
 tmp=prefix+'_oracle.gz';save(tmp,raw);A=decode(parent)[0];L=decode(scalar)[0];O=decode(tmp)[0];words=[16,256,4096]
 D={w:S.cancel(A[10].get(w,0)-sum(c[0]*A[j].get(w,0)for j,c in L.items()))for w in words}
 for key,c in O.items():
  mu=S.cancel(A[key].get(16,0)/D[16])
  for w in words:assert S.cancel(c.get(w,0)-A[key].get(w,0)+mu*D[w])==0;checks+=1
 q=subprocess.run(['work/7958_codec',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_literal_replay',ih,R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],pass_fds=[fd],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
 if count==2:
  for label in ['donor0_coefficient_new_SHA','donor1_coefficient_new_SHA','Gaussian_multiplier_new_SHA','nonpivot_constructed_source_coefficient_new_SHA','duplicate_donor','target_used_as_donor','source_A_reused_as_donor','unbounded_donor_count']:
   tr=old+'_'+label+'.gz';th=hashlib.sha256(gzip.open(tr,'rb').read()).hexdigest()
   q=subprocess.run(['work/7958_codec',parent,tr,f'/proc/self/fd/{fd}',prefix+'_negative_'+label,ih,th,R['output_raw_sha256'],'verify'],pass_fds=[fd],capture_output=True,text=True);assert q.returncode!=0,label;negative.append(label)
  tr=old+'_actual_output_and_footer_all_three_new_hashes.gz';bad=gzip.open(old+'_bad_output.gz','rb').read();th=hashlib.sha256(gzip.open(tr,'rb').read()).hexdigest();badfd=os.memfd_create('as4_bad_actual_RAW',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);os.write(badfd,bad)
  q=subprocess.run(['work/7958_codec',parent,tr,f'/proc/self/fd/{badfd}',prefix+'_bad_actual',ih,th,hashlib.sha256(bad).hexdigest(),'verify'],pass_fds=[badfd],capture_output=True,text=True);assert q.returncode!=0;negative.append('actual_RAW_output_and_footer_all_three_fresh_hashes');os.close(badfd)
 os.close(fd)
 fd=os.memfd_create('as4_multi_RAW_restored',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 q=subprocess.run(['work/8006_native',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_literal_RAW_restore',ih,R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],pass_fds=[fd],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
 os.lseek(fd,0,os.SEEK_SET);restored=os.read(fd,1048576);assert restored==raw
 q=subprocess.run(['work/8006_native',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_overwrite_reject',ih,R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],pass_fds=[fd],capture_output=True,text=True);assert q.returncode!=0
 os.close(fd);cases.append(dict(donors=count,matrix_RAW_identical_to_legacy=True,trace_RAW_identical_to_legacy=True,actual_RAW_all_source_target_native_replay=True,actual_RAW_child_destroyed_and_restored=True))
Path('work/8007_RAW_multi_source_independent_certificate.json').write_text(json.dumps(dict(status='PASS_RAW_MULTI_SOURCE_UNIT_ALL_SYMPY_OUTPUT_IDENTITIES_NATIVE_REPLAY_TAMPER_AND_ACTUAL_DELETE_RESTORE',independent_sympy_output_identities=checks,cases=cases,negative_controls=negative,source_role_and_unknown_inverse_policy_unchanged=True,actual_research_step_not_yet_run=True),indent=2)+'\n')
print('RAW_MULTI_SOURCE_UNIT_CONTROLS_PASS',checks,cases,negative)
