from pathlib import Path
import sys,importlib,json,hashlib,subprocess,time,shutil,datetime,os
sys.path.insert(0,'work');loader=importlib.import_module('7993_complete_source_cache_loader')
start=time.monotonic();cpath=Path('work/7937_discovery_S21_branch_chain.json');c=json.loads(cpath.read_text())
assert c['local_completed_unit_pivots']==3 and c['local_source_AXPY_operations']==159
expected=c['active_raw_sha256'];assert expected=='7672b1b435b6f91f43d37c747e9cfb0bdacadb981d21545fbb1f858db97e84b9'
image='work/7993_source_E01_complete_source_image.json';n=json.load(open(image))['output_RAW_bytes']
control=json.load(open('work/7987_streamed_batch_independent_control_certificate.json'))
assert control['producer_source_sha256']==hashlib.sha256(Path('work/7985_small_pool_codec.cpp').read_bytes()).hexdigest()and control['verifier_source_sha256']==hashlib.sha256(Path('work/7986_small_pool_codec.cpp').read_bytes()).hexdigest()
fd=loader.materialize(image,expected,n,'work/7994_full_source_E_cache')
path=f'/proc/self/fd/{fd}';physical=Path(c['active_matrix_file']);assert physical.is_file()and physical.suffix=='.zst'
reclaim=dict(status='OLD_E_MATRIX_PHYSICAL_CACHE_RECLAIMED_AFTER_DURABLE_E_IMAGE_ALL_RAW_AND_SEALED_INHERITED_CACHE_CHECK',path=str(physical),compressed_bytes=physical.stat().st_size,compressed_sha256=hashlib.file_digest(physical.open('rb'),'sha256').hexdigest(),raw_sha256=expected,durable_complete_image=image,cache_full_RAW_bytes=n,cache_kernel_seals=15)
Path('work/7994_E_parent_physical_cache_reclamation.json').write_text(json.dumps(reclaim,indent=2)+'\n')
c.update(active_matrix_file=image,active_matrix_physical_codec='protected_source_E_complete_image',active_durable_image_file=image,active_image_certificate='work/7994_full_source_E_cache.json');cpath.write_text(json.dumps(c,indent=2)+'\n');physical.unlink()
prefix='/tmp/as4-research/7994_discovery_unit04';name='7994_discovery_unit04'
def run(args,log):
 if time.monotonic()-start>600:raise RuntimeError('ten-minute bounded checkpoint guard; no unverified promotion')
 with open(log,'w')as f:subprocess.run(args,pass_fds=[fd],check=True,stdout=f,stderr=subprocess.STDOUT,timeout=300)
run(['work/7985_codec',path,prefix,expected,'1','32','60'],'work/'+name+'_produce.txt')
R=json.load(open(prefix+'_report.json'));shutil.copy2(prefix+'_report.json','work/'+name+'_producer_certificate.json');assert R['completed_steps']==1
vc='work/'+name+'_literal_replay';args=['work/7986_codec',path,prefix+'_trace.bin.gz',prefix+'_matrix.bin.zst',vc,expected,R['trace_raw_sha256'],R['output_raw_sha256'],'verify']
run(args,'work/'+name+'_replay.txt');V=json.load(open(vc+'.json'));assert V['actual_output_cells_exactly_compared']==R['output_cells']
child=Path(prefix+'_matrix.bin.zst');rec=dict(status='VERIFIED_NONACTIVE_UNIT_CANDIDATE_REMOVED_FOR_ACTUAL_RESTORE',path=str(child),compressed_bytes=child.stat().st_size,compressed_sha256=hashlib.file_digest(child.open('rb'),'sha256').hexdigest(),raw_sha256=R['output_raw_sha256'],durable_parent=image)
Path('work/'+name+'_candidate_recovery_reclamation.json').write_text(json.dumps(rec,indent=2)+'\n');child.unlink()
wc='work/'+name+'_literal_restore';args[4]=wc;args[-1]='restore';run(args,'work/'+name+'_restore.txt');W=json.load(open(wc+'.json'))
assert W['output_raw_sha256']==R['output_raw_sha256']and W['output_cells_restored_without_old_output']==R['output_cells']
g=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert g['completed_unit_pivots_from_original_PL_root']==160 and g['active_raw_sha256']==c['full_parent_raw_sha256']
cycle=dict(status='PASS_LOCAL_UNIT_GAUSS_AFTER_PROTECTED_SOURCE_PRECONDITIONING_ALL_ACTUAL_CELLS_AND_ACTUAL_RESTORE',index=len(c['cycles'])+1,input_prefix=c['active_prefix'],input_matrix_file=image,input_raw_sha256=expected,output_prefix=prefix,output_matrix_file=str(child),output_raw_sha256=R['output_raw_sha256'],literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],literal_trace_magic='AS4T',literal_trace_version=24,completed_steps=1,source_AXPY_operations=0,producer_certificate='work/'+name+'_producer_certificate.json',literal_replay_certificate=vc+'.json',literal_restore_certificate=wc+'.json',output_source_count=R['output_source_count'],output_rows=R['output_rows'],output_unknown_numerator_terms=R['output_unknown_numerator_terms'],all_targets_zero=R['all_targets_zero'],all_changed_cell_ZZ_identities=V['all_changed_cell_ZZ_identities'],discovery_only=True,global_verified_Gauss_total_unchanged=160,full_parent_completion_verified=False,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
c['cycles'].append(cycle);c.update(active_prefix=prefix,active_matrix_file=str(child),active_matrix_physical_codec='zstd',active_durable_image_file=str(child),active_raw_sha256=R['output_raw_sha256'],active_local_proof=vc+'.json',local_completed_unit_pivots=4,local_source_AXPY_operations=159,all_targets_zero=R['all_targets_zero'],parent_complete_source_E_image_retained=image);cpath.write_text(json.dumps(c,indent=2)+'\n')
p=Path('research/STATE.json');s=json.loads(p.read_text());s['last_checkpoint'].update(S21_discovery_active_prefix=prefix,S21_discovery_active_raw_sha256=R['output_raw_sha256'],S21_discovery_active_matrix_file=str(child),S21_discovery_local_unit_pivots=4,S21_discovery_local_source_AXPY_operations=159);p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
os.close(fd);print('LOCAL_UNIT4_AFTER_SOURCE_E_FULL_ACTUAL_OUTPUT_AND_ACTUAL_RESTORE_PASS',json.dumps(cycle),flush=True)
