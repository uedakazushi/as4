"""Replace a known unit vector by another source combination and zero exact proportional columns."""
from pathlib import Path
import sys,importlib,os,json,hashlib,subprocess,shutil,time,datetime,gzip
sys.path.insert(0,'work');loader=importlib.import_module('8072_complete_source_cache_loader_bounded_graph');snapshotter=importlib.import_module('8018_verified_snapshot_helper')
start=time.monotonic();cpath=Path('work/7937_discovery_S21_branch_chain.json');c=json.loads(cpath.read_text())
assert c['local_completed_unit_pivots']==9 and c['local_source_AXPY_operations']==311
assert json.load(open('work/8015_source_E_RAW_independent_compatibility.json'))['status'].startswith('PASS_')
ind=json.load(open('work/8078_unit_syzygy_exact_scalar_certificate.json'));assert ind['status'].startswith('PASS_')
expected=c['active_raw_sha256'];candidates=json.load(open('work/8078_unit_syzygy_and_zeroing_candidates.json'))
assert all(x['input_raw_sha256']==expected for x in candidates)and expected==ind['input_raw_sha256']
assert json.load(open('work/8068_zero_auxiliary_unit_independent_certificate.json'))['status'].startswith('PASS_')
s=json.load(open('research/STATE.json'));last=datetime.datetime.fromisoformat(s['last_checkpoint']['last_successful_push_at_utc'].replace('Z','+00:00'));assert(datetime.datetime.now(datetime.timezone.utc)-last).total_seconds()<1200
parent_physical=Path(c['active_matrix_file']);parent_image=c['active_durable_image_file'];assert parent_physical.suffix=='.zst'and parent_physical.is_file()
old=json.load(open(c['cycles'][-1]['producer_certificate']));inputbytes=old.get('output_raw_bytes',old.get('output_RAW_bytes'));oldNN=old.get('output_unknown_numerator_terms',old.get('output_NN'))
fd=loader.materialize(str(parent_physical),expected,inputbytes,'work/8079_parent_physical_cache')
def run(args,log,fds):
 if time.monotonic()-start>900:raise RuntimeError('fifteen-minute bounded checkpoint guard; parent remains until all proofs complete')
 with open(log,'w')as out:subprocess.run(args,pass_fds=fds,check=True,stdout=out,stderr=subprocess.STDOUT,timeout=300)
previews=[]
for i,candidate in enumerate(candidates):
 pp='work/8079_actual_zero_auxiliary_case'+str(i)+'_preview'
 run(['work/8067_native',f'/proc/self/fd/{fd}',candidate['file'],pp,expected,candidate['raw_sha256'],str(candidate['source_a']),str(candidate['pivot_word'])],pp+'.txt',[fd])
 previews.append(json.load(open(pp+'.json')))
best=min(range(len(previews)),key=lambda i:(previews[i]['total_target_terms_after'],previews[i]['constructed_source_terms']))
candidate=candidates[best];preview=previews[best];ops=candidate['source_ops_file'];opsha=candidate['source_ops_raw_sha256']
assert preview['source_A_terms_before']==candidate['source_A_terms_before'] and preview['donors']==3
Path('work/8079_selected_actual_zero_auxiliary_candidate.json').write_text(json.dumps(dict(candidate_index=best,candidate=candidate,preview=preview,all_preview_target_NN=[x['total_target_terms_after']for x in previews]),indent=2)+'\n')
childfd=loader.new_cache(2*1024**3-1);prefix='/tmp/as4-research/8079_discovery_unit_syzygy_zeroing_E05';name='8079_discovery_unit_syzygy_zeroing_E05'
run(['work/8014_raw_source_E',f'/proc/self/fd/{fd}',ops,prefix,expected,opsha,f'/proc/self/fd/{childfd}'],'work/'+name+'_produce.txt',[fd,childfd])
R=json.load(open(prefix+'_report.json'));shutil.copy2(prefix+'_report.json','work/'+name+'_producer_certificate.json');R['output_raw_bytes']=R['output_RAW_bytes']
assert R['sources']==679 and R['targets']==3 and R['changed_sources']==54 and R['source_AXPY_summands']==56 and R['output_NN']==oldNN-candidate['predicted_zeroing_NN_saving']-preview['source_A_terms_before']+preview['constructed_source_terms']
loader.seal_and_check(childfd,R['output_raw_sha256'],R['output_raw_bytes'])
vc='work/'+name+'_literal_RAW_replay'
run(['work/7978_source_E',f'/proc/self/fd/{fd}',ops,f'/proc/self/fd/{childfd}',vc,expected,opsha,R['output_raw_sha256'],'verify'],'work/'+name+'_replay.txt',[fd,childfd])
V=json.load(open(vc+'.json'));assert V['all_targets_unchanged']and V['output_NN']==R['output_NN']
os.close(childfd)
Path('work/'+name+'_actual_RAW_child_deletion.json').write_text(json.dumps(dict(status='VERIFIED_RAW_CHILD_ACTUALLY_CLOSED_BEFORE_FRESH_LITERAL_RESTORATION',raw_sha256=R['output_raw_sha256'],RAW_bytes=R['output_raw_bytes'],source_physical_parent_retained=str(parent_physical)),indent=2)+'\n')
childfd=loader.new_cache(R['output_raw_bytes']);wc='work/'+name+'_literal_RAW_restore.json'
run(['work/7989_materialize_E_raw',f'/proc/self/fd/{fd}',ops,f'/proc/self/fd/{childfd}',expected,opsha,R['output_raw_sha256'],wc],'work/'+name+'_restore.txt',[fd,childfd])
W=json.load(open(wc));assert W['raw_sha256']==R['output_raw_sha256']and W['RAW_bytes']==R['output_raw_bytes']and W['NN']==R['output_NN']and W['sources']==679
loader.seal_and_check(childfd,R['output_raw_sha256'],R['output_raw_bytes']);shutil.copy2(ops,prefix+'_trace.bin.gz');descriptor='work/8079_unit_syzygy_zeroing_E05_complete_source_image.json'
d=dict(kind='protected_source_E_complete_image',parent_image=parent_image,input_raw_sha256=expected,input_RAW_bytes=inputbytes,literal_ops_file=prefix+'_trace.bin.gz',literal_ops_raw_sha256=opsha,output_raw_sha256=R['output_raw_sha256'],output_RAW_bytes=R['output_raw_bytes'],sources=679,targets=3,all_source_and_target_rows_retained=True,actual_full_output_verification=vc+'.json',actual_deleted_RAW_output_restoration=wc);Path(descriptor).write_text(json.dumps(d,indent=2)+'\n')
run(['work/8077_native',f'/proc/self/fd/{childfd}','work/8079_actual_post_E_source_mass.json',R['output_raw_sha256']],'work/'+name+'_full_source_mass_check.txt',[childfd])
mass=json.load(open('work/8079_actual_post_E_source_mass.json'));bykey={a['source']:a for a in mass['source_mass']}
assert all(bykey[key]['rows']==0 for key in candidate['zeroing_destinations'])and bykey[candidate['source_a']]['NN']==preview['constructed_source_terms']and bykey[candidate['source_a']]['known_units']>=1
run(['work/7988_codec',f'/proc/self/fd/{childfd}','work/8079_unit_syzygy_zeroing_E05_fresh_small_numerators',R['output_raw_sha256']],'work/'+name+'_fresh_extraction.txt',[childfd])
fresh=json.load(open('work/8079_unit_syzygy_zeroing_E05_fresh_small_numerators.json'));assert fresh['input_raw_sha256']==R['output_raw_sha256']
assert fresh['known_unit_source_cells']>=1
print('UNIT_SYZYGY_ZEROING_E05_ALL_RAW_V_AND_ACTUAL_W_PASS',R['output_NN'],fresh['known_unit_source_cells'],flush=True)
final,snapshot=snapshotter.save_snapshot(parent_physical,parent_image,childfd,descriptor,R,prefix,name)
g=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert g['completed_unit_pivots_from_original_PL_root']==160 and g['active_raw_sha256']==c['full_parent_raw_sha256']
cycle=dict(status='PASS_LOCAL_UNIT_SYZYGY_AND_53_ACTUAL_PROPORTIONAL_SOURCE_ZEROING_E_ALL_ACTUAL_OUTPUT_AND_ACTUAL_RAW_DELETE_RESTORE',index=len(c['cycles'])+1,input_prefix=c['active_prefix'],input_matrix_file=parent_image,input_raw_sha256=expected,output_prefix=prefix,output_matrix_file=str(final)if final.exists()else descriptor,output_raw_sha256=R['output_raw_sha256'],literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=opsha,literal_trace_magic='AS4E',literal_trace_version=28,completed_steps=0,source_AXPY_operations=R['source_AXPY_summands'],source_preconditioned_columns=R['changed_sources'],producer_certificate='work/'+name+'_producer_certificate.json',literal_replay_certificate=vc+'.json',literal_restore_certificate=wc,output_source_count=679,output_rows=R['output_rows'],output_unknown_numerator_terms=R['output_NN'],all_targets_zero=False,all_targets_unchanged=True,all_changed_cell_ZZ_identities=V['actual_changed_source_ZZ'],fresh_known_unit_source_cells=fresh['known_unit_source_cells'],discovery_only=True,global_verified_Gauss_total_unchanged=160,full_parent_completion_verified=False,durable_complete_source_image=descriptor,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
c['cycles'].append(cycle);c.update(active_prefix=prefix,active_matrix_file=cycle['output_matrix_file'],active_matrix_physical_codec='zstd'if final.exists()else'protected_source_E_complete_image',active_durable_image_file=descriptor,active_raw_sha256=R['output_raw_sha256'],active_local_proof=vc+'.json',local_completed_unit_pivots=9,local_source_AXPY_operations=311+R['source_AXPY_summands'],all_targets_zero=False);cpath.write_text(json.dumps(c,indent=2)+'\n')
p=Path('research/STATE.json');s=json.loads(p.read_text());s['last_checkpoint'].update(S21_discovery_active_prefix=prefix,S21_discovery_active_raw_sha256=R['output_raw_sha256'],S21_discovery_active_matrix_file=cycle['output_matrix_file'],S21_discovery_local_unit_pivots=9,S21_discovery_local_source_AXPY_operations=c['local_source_AXPY_operations']);p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
os.close(fd);os.close(childfd);print('ACTUAL_UNIT_SYZYGY_ZEROING_E05_FINAL_PASS',json.dumps(cycle),flush=True)
