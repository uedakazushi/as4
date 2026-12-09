from pathlib import Path
import sys,importlib,os,json,time,hashlib,subprocess,datetime
sys.path.insert(0,'work');loader=importlib.import_module('7993_complete_source_cache_loader');snap=importlib.import_module('8018_verified_snapshot_helper')
start=time.monotonic();cpath=Path('work/7937_discovery_S21_branch_chain.json');c=json.loads(cpath.read_text())
assert c['local_completed_unit_pivots']==5 and c['local_source_AXPY_operations']==162
name='8018_discovery_source_E02';prefix='/tmp/as4-research/'+name
R=json.load(open('work/'+name+'_producer_certificate.json'));R['output_raw_bytes']=R['output_RAW_bytes']
vc='work/'+name+'_literal_RAW_replay.json';wc='work/'+name+'_literal_RAW_restore.json';V=json.load(open(vc));W=json.load(open(wc))
expected=c['active_raw_sha256'];assert R['input_raw_sha256']==expected and R['output_raw_sha256']==V['output_raw_sha256']==W['raw_sha256']
assert V['actual_changed_source_ZZ']==7444 and V['all_targets_unchanged']and W['RAW_bytes']==R['output_raw_bytes']and R['output_NN']==37980416
ops='work/8013_actual_source_E_preview_accepted_ops.bin.gz';opsha=R['literal_ops_raw_sha256']
fd=loader.materialize(c['active_matrix_file'],expected,1505119038,'work/8018_resume_parent_cache');childfd=loader.new_cache(R['output_raw_bytes'])
try:
 with open('work/8018_resume_child_cache.txt','w')as out:
  subprocess.run(['work/7989_materialize_E_raw',f'/proc/self/fd/{fd}',ops,f'/proc/self/fd/{childfd}',expected,opsha,R['output_raw_sha256'],'work/8018_resumed_child_cache.json'],pass_fds=[fd,childfd],check=True,stdout=out,stderr=subprocess.STDOUT,timeout=300)
 loader.seal_and_check(childfd,R['output_raw_sha256'],R['output_raw_bytes'])
 descriptor='work/8018_source_E02_complete_source_image.json';d=json.load(open(descriptor));assert d['output_raw_sha256']==R['output_raw_sha256']and d['input_raw_sha256']==expected
 fresh=json.load(open('work/8018_source_E02_fresh_small_numerators.json'));assert fresh['input_raw_sha256']==R['output_raw_sha256']
 final,snapshot=snap.save_snapshot(Path(c['active_matrix_file']),'work/8008_unit05_complete_source_image.json',childfd,descriptor,R,prefix,name)
 g=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert g['completed_unit_pivots_from_original_PL_root']==160 and g['active_raw_sha256']==c['full_parent_raw_sha256']
 cycle=dict(status='PASS_LOCAL_PROTECTED_SOURCE_E52_ALL_ACTUAL_OUTPUT_AND_ACTUAL_RAW_DELETE_RESTORE_SNAPSHOT_RESUMED',index=len(c['cycles'])+1,input_prefix=c['active_prefix'],input_matrix_file='work/8008_unit05_complete_source_image.json',input_raw_sha256=expected,output_prefix=prefix,output_matrix_file=str(final)if final.exists()else descriptor,output_raw_sha256=R['output_raw_sha256'],literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=opsha,literal_trace_magic='AS4E',literal_trace_version=28,completed_steps=0,source_AXPY_operations=86,source_preconditioned_columns=52,producer_certificate='work/'+name+'_producer_certificate.json',literal_replay_certificate=vc,literal_restore_certificate=wc,resumed_full_source_cache_certificate='work/8018_resumed_child_cache.json',output_source_count=683,output_rows=R['output_rows'],output_unknown_numerator_terms=R['output_NN'],all_targets_zero=False,all_targets_unchanged=True,all_changed_cell_ZZ_identities=7444,fresh_known_unit_source_cells=fresh['known_unit_source_cells'],discovery_only=True,global_verified_Gauss_total_unchanged=160,full_parent_completion_verified=False,durable_complete_source_image=descriptor,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 c['cycles'].append(cycle);c.update(active_prefix=prefix,active_matrix_file=cycle['output_matrix_file'],active_matrix_physical_codec='zstd'if final.exists()else'protected_source_E_complete_image',active_durable_image_file=descriptor,active_raw_sha256=R['output_raw_sha256'],active_local_proof=vc,local_completed_unit_pivots=5,local_source_AXPY_operations=248,all_targets_zero=False);cpath.write_text(json.dumps(c,indent=2)+'\n')
 p=Path('research/STATE.json');s=json.loads(p.read_text());s['last_checkpoint'].update(S21_discovery_active_prefix=prefix,S21_discovery_active_raw_sha256=R['output_raw_sha256'],S21_discovery_active_matrix_file=cycle['output_matrix_file'],S21_discovery_local_unit_pivots=5,S21_discovery_local_source_AXPY_operations=248);p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
 print('SOURCE_E02_PREVIOUS_ALL_MATH_PROOFS_REUSED_NEW_FULL_CACHE_RAW_VERIFIED_SNAPSHOT_PROMOTED',json.dumps(cycle),flush=True)
finally:os.close(fd);os.close(childfd)
