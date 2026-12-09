"""One bounded full-source compound-unit step; checkpoint may run during reconstruction."""
from pathlib import Path
import sys,importlib,os,json,subprocess,shutil,time,datetime,hashlib,fcntl
sys.path.insert(0,'work');loader=importlib.import_module('7993_complete_source_cache_loader')
start=time.monotonic();cpath=Path('work/7937_discovery_S21_branch_chain.json');c=json.loads(cpath.read_text())
assert c['local_completed_unit_pivots']==7 and c['local_source_AXPY_operations']==248
assert json.load(open('work/8007_RAW_multi_source_independent_certificate.json'))['status'].startswith('PASS_')
assert json.load(open('work/8030_unit7_candidates_independent_Sympy.json'))['status'].startswith('PASS_')
expected=c['active_raw_sha256'];parent_image=c['active_durable_image_file'];parent_physical=Path(c['active_matrix_file'])
old=json.load(open(c['cycles'][-1]['producer_certificate']));input_bytes=old['output_raw_bytes']
assert expected==old['output_raw_sha256']
def run(args,log,fds):
 if time.monotonic()-start>1500:raise RuntimeError('bounded twenty-five-minute worker guard; no unverified promotion')
 with open(log,'w')as out:subprocess.run(args,pass_fds=fds,check=True,stdout=out,stderr=subprocess.STDOUT,timeout=300)
print('RECONSTRUCT_ALL_SOURCE_RAW_START',expected,flush=True)
fd=loader.materialize(str(parent_physical),expected,input_bytes,'work/8032_parent_complete_source_reconstruction')
print('RECONSTRUCT_ALL_SOURCE_RAW_FULL_SHA_SEALED',time.monotonic()-start,flush=True)
candidates=json.load(open('work/8030_unit7_candidate_scalars.json'));previews=[]
for i,candidate in enumerate(candidates):
 assert candidate['input_raw_sha256']==expected
 pp='work/8032_candidate'+str(i)+'_preview'
 run(['work/8004_native',f'/proc/self/fd/{fd}',candidate['file'],pp,expected,candidate['raw_sha256'],str(candidate['source_a']),str(candidate['pivot_word'])],pp+'.txt',[fd])
 preview=json.load(open(pp+'.json'));previews.append(preview)
 print('ACTUAL_FULL_SOURCE_PREVIEW',i,preview['total_target_terms_after'],time.monotonic()-start,flush=True)
best=min(range(len(previews)),key=lambda i:(previews[i]['total_target_terms_after'],candidates[i]['source_AXPY_operations']))
candidate=candidates[best];preview=previews[best]
Path('work/8032_selected_candidate.json').write_text(json.dumps(dict(candidate_index=best,selection='minimum_actual_all_target_numerator_terms_after',candidate=candidate,preview=preview,all_scores=[x['total_target_terms_after']for x in previews]),indent=2)+'\n')
# A checkpoint may save the pending reconstruction. Never start P after its push-age admission.
s=json.load(open('research/STATE.json'));pushed=datetime.datetime.fromisoformat(s['last_checkpoint']['last_successful_push_at_utc'].replace('Z','+00:00'))
age=(datetime.datetime.now(datetime.timezone.utc)-pushed).total_seconds()
assert age<1200, 'checkpoint required before starting a new actual compound step'
childfd=loader.new_cache(2*1024**3-1);prefix='/tmp/as4-research/8032_discovery_compound_unit08';name='8032_discovery_compound_unit08'
run(['work/8005_native',f'/proc/self/fd/{fd}',candidate['file'],prefix,expected,candidate['raw_sha256'],str(candidate['source_a']),str(candidate['pivot_word']),f'/proc/self/fd/{childfd}'],'work/'+name+'_produce.txt',[fd,childfd])
R=json.load(open(prefix+'_report.json'));shutil.copy2(prefix+'_report.json','work/'+name+'_producer_certificate.json')
assert R['output_source_count']==680 and R['source_axpy_operations']==candidate['source_AXPY_operations']and R['completed_steps']==1
assert R['target_unknown_numerator_terms']==[r['terms_after']for r in preview['target_previews']]
loader.seal_and_check(childfd,R['output_raw_sha256'],R['output_raw_bytes'])
vc='work/'+name+'_literal_RAW_replay'
run(['work/7958_codec',f'/proc/self/fd/{fd}',prefix+'_trace.bin.gz',f'/proc/self/fd/{childfd}',vc,expected,R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],'work/'+name+'_replay.txt',[fd,childfd])
V=json.load(open(vc+'.json'))
assert V['actual_output_cells_exactly_compared']==R['output_cells']and V['actual_source_AXPY_integer_cell_identities']==R['producer_AXPY_column_ZZ_checks']and V['actual_Gaussian_changed_cell_ZZ_identities']==R['Gaussian_changed_cells_pending_full_ZZ_replay']
os.close(childfd)
Path('work/'+name+'_actual_RAW_child_deletion.json').write_text(json.dumps(dict(status='ACTUAL_VERIFIED_RAW_CHILD_CLOSED_BEFORE_FRESH_LITERAL_RESTORATION',raw_sha256=R['output_raw_sha256'],RAW_bytes=R['output_raw_bytes'],seals=15,parent_complete_image_retained=parent_image),indent=2)+'\n')
childfd=loader.new_cache(R['output_raw_bytes']);wc='work/'+name+'_literal_RAW_restore'
run(['work/8006_native',f'/proc/self/fd/{fd}',prefix+'_trace.bin.gz',f'/proc/self/fd/{childfd}',wc,expected,R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],'work/'+name+'_restore.txt',[fd,childfd])
W=json.load(open(wc+'.json'));assert W['output_raw_sha256']==R['output_raw_sha256']and W['output_cells_restored_without_old_output']==R['output_cells']
loader.seal_and_check(childfd,R['output_raw_sha256'],R['output_raw_bytes'])
descriptor='work/8032_unit08_complete_source_image.json'
d=dict(kind='literal_multi_source_trace27_complete_image',parent_image=parent_image,input_raw_sha256=expected,input_RAW_bytes=input_bytes,literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],output_raw_sha256=R['output_raw_sha256'],output_RAW_bytes=R['output_raw_bytes'],sources=680,targets=3,all_source_and_target_rows_retained=True,actual_full_output_verification=vc+'.json',actual_deleted_RAW_output_restoration=wc+'.json')
Path(descriptor).write_text(json.dumps(d,indent=2)+'\n')
run(['work/7988_codec',f'/proc/self/fd/{childfd}','work/8032_after_unit8_fresh_small_numerators',R['output_raw_sha256']],'work/'+name+'_fresh_extraction.txt',[childfd])
fresh=json.load(open('work/8032_after_unit8_fresh_small_numerators.json'))
# Physical cache is optional. The complete source image and full R/V/W always survive.
final=Path(prefix+'_matrix.bin.zst');temp=Path(str(final)+'.incomplete')
try:
 assert not final.exists()and not temp.exists()
 os.lseek(childfd,0,os.SEEK_SET)
 with temp.open('xb')as output:
  p=subprocess.Popen(['zstd','-15','--long=27','--check','--single-thread','-c'],stdin=subprocess.PIPE,stdout=output)
  try:
   for block in iter(lambda:os.read(childfd,1048576),b''):
    if shutil.disk_usage('/tmp').free<32*1024*1024 or time.monotonic()-start>1650:raise RuntimeError('physical snapshot free32MiB/time guard')
    p.stdin.write(block)
   p.stdin.close();assert p.wait(timeout=60)==0
  except BaseException:p.kill();p.wait();raise
 p=subprocess.Popen(['zstd','-d','-c',str(temp)],stdout=subprocess.PIPE);h=hashlib.sha256();n=0
 for block in iter(lambda:p.stdout.read(1048576),b''):h.update(block);n+=len(block)
 assert p.wait()==0 and h.hexdigest()==R['output_raw_sha256']and n==R['output_raw_bytes']
 os.replace(temp,final);snapshot=dict(status='PASS_COMPLETE_ZSTD15_SNAPSHOT_ALL_RAW_SHA_BYTES_AND_CHECKSUM',file=str(final),compressed_bytes=final.stat().st_size,compressed_sha256=hashlib.file_digest(final.open('rb'),'sha256').hexdigest(),raw_sha256=R['output_raw_sha256'])
except Exception as e:
 snapshot=dict(status='PHYSICAL_CACHE_UNAVAILABLE_ALL_MATHEMATICAL_PROOFS_AND_COMPLETE_SOURCE_IMAGE_RETAINED',reason=str(e),durable_image=descriptor)
 if temp.exists():snapshot['partial_compressed_bytes']=temp.stat().st_size;temp.unlink()
Path('work/'+name+'_snapshot.json').write_text(json.dumps(snapshot,indent=2)+'\n')
g=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert g['completed_unit_pivots_from_original_PL_root']==160 and g['active_raw_sha256']==c['full_parent_raw_sha256']
cycle=dict(status='PASS_LOCAL_COMPOUND_UNIT_ALL_ACTUAL_RAW_OUTPUT_AND_ACTUAL_RAW_DELETE_RESTORE',index=len(c['cycles'])+1,input_prefix=c['active_prefix'],input_matrix_file=parent_image,input_raw_sha256=expected,output_prefix=prefix,output_matrix_file=str(final)if final.exists()else descriptor,output_raw_sha256=R['output_raw_sha256'],literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],literal_trace_magic='AS4T',literal_trace_version=27,completed_steps=1,source_AXPY_operations=candidate['source_AXPY_operations'],producer_certificate='work/'+name+'_producer_certificate.json',literal_replay_certificate=vc+'.json',literal_restore_certificate=wc+'.json',output_source_count=680,output_rows=R['output_rows'],output_unknown_numerator_terms=R['output_unknown_numerator_terms'],all_targets_zero=R['all_targets_zero'],all_changed_cell_ZZ_identities=V['all_changed_cell_ZZ_identities'],fresh_known_unit_source_cells=fresh['known_unit_source_cells'],discovery_only=True,global_verified_Gauss_total_unchanged=160,full_parent_completion_verified=False,durable_complete_source_image=descriptor,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
c['cycles'].append(cycle);c.update(active_prefix=prefix,active_matrix_file=cycle['output_matrix_file'],active_matrix_physical_codec='zstd'if final.exists()else'literal_multi_source_trace27_complete_image',active_durable_image_file=descriptor,active_raw_sha256=R['output_raw_sha256'],active_local_proof=vc+'.json',local_completed_unit_pivots=8,local_source_AXPY_operations=248+candidate['source_AXPY_operations'],all_targets_zero=R['all_targets_zero']);cpath.write_text(json.dumps(c,indent=2)+'\n')
p=Path('research/STATE.json');s=json.loads(p.read_text());s['last_checkpoint'].update(S21_discovery_active_prefix=prefix,S21_discovery_active_raw_sha256=R['output_raw_sha256'],S21_discovery_active_matrix_file=cycle['output_matrix_file'],S21_discovery_local_unit_pivots=8,S21_discovery_local_source_AXPY_operations=c['local_source_AXPY_operations']);p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
os.close(fd);os.close(childfd);print('LOCAL_COMPOUND_UNIT8_COMPLETE',json.dumps(cycle),flush=True)
