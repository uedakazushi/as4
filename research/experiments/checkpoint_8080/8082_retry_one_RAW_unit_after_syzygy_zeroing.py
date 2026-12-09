from pathlib import Path
import sys,importlib,os,json,time,subprocess,hashlib,shutil,datetime
sys.path.insert(0,'work');loader=importlib.import_module('8072_complete_source_cache_loader_bounded_graph');snapshotter=importlib.import_module('8018_verified_snapshot_helper')
assert json.load(open('work/8072_complete_source_graph_controls.json'))['status'].startswith('PASS_')
start=time.monotonic();cpath=Path('work/7937_discovery_S21_branch_chain.json');c=json.loads(cpath.read_text())
assert c['local_completed_unit_pivots']==9 and c['local_source_AXPY_operations']==367 and c['active_raw_sha256']=='31da5af7a6183b482335ad7746c2b6eb59f829ac37ba7cd16dfded021d76e18f'
local0=c['local_completed_unit_pivots'];axpy0=c['local_source_AXPY_operations'];ns0=c['cycles'][-1]['output_source_count']
previous=json.load(open(c['cycles'][-1]['producer_certificate']));n0=previous.get('output_raw_bytes',previous.get('output_RAW_bytes'));assert n0 and previous['output_raw_sha256']==c['active_raw_sha256']
last=datetime.datetime.fromisoformat(json.load(open('research/STATE.json'))['last_checkpoint']['last_successful_push_at_utc'].replace('Z','+00:00'));assert(datetime.datetime.now(datetime.timezone.utc)-last).total_seconds()<1200
expected=c['active_raw_sha256']
assert json.load(open('work/7999_RAW_unit_output_independent_compatibility.json'))['status'].startswith('PASS_')
parent_physical=Path(c['active_matrix_file']);parent_image=c['active_durable_image_file'];assert parent_physical.suffix=='.zst'and parent_physical.exists()
fd=loader.materialize(str(parent_physical),expected,n0,'work/8082_parent_physical_cache')
def run(args,log,fds,check=True):
 if time.monotonic()-start>900:raise RuntimeError('fifteen-minute bounded checkpoint guard')
 with open(log,'w')as out:return subprocess.run(args,pass_fds=fds,check=check,stdout=out,stderr=subprocess.STDOUT,timeout=300)
for requested in [1]:
 childfd=loader.new_cache(2*1024**3-1);name='8082_discovery_unit_batch_after_syzygy_zeroing_s'+str(requested);prefix='/tmp/as4-research/'+name
 try:
  q=run(['work/7997_raw_unit_producer',f'/proc/self/fd/{fd}',prefix,expected,str(requested),'32','60',f'/proc/self/fd/{childfd}'],'work/'+name+'_produce.txt',[fd,childfd],False)
 except subprocess.TimeoutExpired:
  os.close(childfd)
  if requested==1:raise
  continue
 if q.returncode==0:break
 log=Path('work/'+name+'_produce.txt').read_text()
 Path('work/'+name+'_failed_RAW_candidate.json').write_text(json.dumps(dict(status='FAILED_UNVERIFIED_RAW_UNIT_CANDIDATE_PARENT_UNCHANGED',RAW_bytes=os.fstat(childfd).st_size,requested_steps=requested,input_raw_sha256=expected,returncode=q.returncode),indent=2)+'\n');os.close(childfd)
 if requested==1 or not any(s in log for s in ['GUARD','LIMIT','RESOURCE']):raise RuntimeError('unit producer failed; inspect exact preserved log')
else:raise RuntimeError('no complete RAW unit batch')
R=json.load(open(prefix+'_report.json'));shutil.copy2(prefix+'_report.json','work/'+name+'_producer_certificate.json');steps=R['completed_steps'];assert 1<=steps<=requested and R['output_source_count']==ns0-steps
loader.seal_and_check(childfd,R['output_raw_sha256'],R['output_raw_bytes'])
vc='work/'+name+'_literal_RAW_replay'
run(['work/7986_codec',f'/proc/self/fd/{fd}',prefix+'_trace.bin.gz',f'/proc/self/fd/{childfd}',vc,expected,R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],'work/'+name+'_replay.txt',[fd,childfd])
V=json.load(open(vc+'.json'));assert V['actual_output_cells_exactly_compared']==R['output_cells']
os.close(childfd);Path('work/'+name+'_actual_RAW_child_deletion.json').write_text(json.dumps(dict(status='ACTUAL_VERIFIED_RAW_CHILD_CLOSED_BEFORE_FRESH_RESTORATION',raw_sha256=R['output_raw_sha256'],RAW_bytes=R['output_raw_bytes'],kernel_seals=15,parent_physical_retained=str(parent_physical)),indent=2)+'\n')
childfd=loader.new_cache(R['output_raw_bytes']);wc='work/'+name+'_literal_RAW_restore'
run(['work/7995_materialize_trace24_RAW',f'/proc/self/fd/{fd}',prefix+'_trace.bin.gz',f'/proc/self/fd/{childfd}',wc,expected,R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],'work/'+name+'_restore.txt',[fd,childfd])
W=json.load(open(wc+'.json'));assert W['output_raw_sha256']==R['output_raw_sha256']and W['output_cells_restored_without_old_output']==R['output_cells'];loader.seal_and_check(childfd,R['output_raw_sha256'],R['output_raw_bytes'])
descriptor='work/8082_unit_batch_complete_source_image.json';d=dict(kind='literal_unit_trace24_complete_image',parent_image=parent_image,input_raw_sha256=expected,input_RAW_bytes=n0,literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],output_raw_sha256=R['output_raw_sha256'],output_RAW_bytes=R['output_raw_bytes'],sources=R['output_source_count'],targets=3,all_source_and_target_rows_retained=True,actual_full_output_verification=vc+'.json',actual_deleted_RAW_output_restoration=wc+'.json');Path(descriptor).write_text(json.dumps(d,indent=2)+'\n')
run(['work/7988_codec',f'/proc/self/fd/{childfd}','work/8082_after_unit_batch_fresh_small_numerators',R['output_raw_sha256']],'work/'+name+'_fresh_extraction.txt',[childfd])
fresh=json.load(open('work/8082_after_unit_batch_fresh_small_numerators.json'));print('RAW_UNIT_BATCH_ALL_OUTPUT_AND_ACTUAL_RAW_RESTORE_PASS',steps,'fresh unit cells',fresh['known_unit_source_cells'],flush=True)
final,snapshot=snapshotter.save_snapshot(parent_physical,parent_image,childfd,descriptor,R,prefix,name)
g=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert g['completed_unit_pivots_from_original_PL_root']==160 and g['active_raw_sha256']==c['full_parent_raw_sha256']
cycle=dict(status='PASS_LOCAL_RAW_UNIT_BATCH_ALL_ACTUAL_OUTPUT_AND_ACTUAL_RAW_CHILD_DELETE_RESTORE',index=len(c['cycles'])+1,input_prefix=c['active_prefix'],input_matrix_file=parent_image,input_raw_sha256=expected,output_prefix=prefix,output_matrix_file=str(final)if final.exists()else descriptor,output_raw_sha256=R['output_raw_sha256'],literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],literal_trace_magic='AS4T',literal_trace_version=24,completed_steps=steps,source_AXPY_operations=0,producer_certificate='work/'+name+'_producer_certificate.json',literal_replay_certificate=vc+'.json',literal_restore_certificate=wc+'.json',output_source_count=R['output_source_count'],output_rows=R['output_rows'],output_unknown_numerator_terms=R['output_unknown_numerator_terms'],all_targets_zero=R['all_targets_zero'],all_changed_cell_ZZ_identities=V['all_changed_cell_ZZ_identities'],fresh_known_unit_source_cells=fresh['known_unit_source_cells'],discovery_only=True,global_verified_Gauss_total_unchanged=160,full_parent_completion_verified=False,durable_complete_source_image=descriptor,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
c['cycles'].append(cycle);c.update(active_prefix=prefix,active_matrix_file=cycle['output_matrix_file'],active_matrix_physical_codec='zstd'if final.exists()else'literal_unit_trace24_complete_image',active_durable_image_file=descriptor,active_raw_sha256=R['output_raw_sha256'],active_local_proof=vc+'.json',local_completed_unit_pivots=local0+steps,local_source_AXPY_operations=axpy0,all_targets_zero=R['all_targets_zero']);cpath.write_text(json.dumps(c,indent=2)+'\n')
p=Path('research/STATE.json');s=json.loads(p.read_text());s['last_checkpoint'].update(S21_discovery_active_prefix=prefix,S21_discovery_active_raw_sha256=R['output_raw_sha256'],S21_discovery_active_matrix_file=cycle['output_matrix_file'],S21_discovery_local_unit_pivots=local0+steps,S21_discovery_local_source_AXPY_operations=axpy0);p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
os.close(fd);os.close(childfd);print('RAW_UNIT_BATCH_FINAL_PASS',json.dumps(cycle),flush=True)
