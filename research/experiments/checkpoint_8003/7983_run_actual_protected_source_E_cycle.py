from pathlib import Path
import os,fcntl,hashlib,json,subprocess,time,shutil,datetime
start=time.monotonic();cpath=Path('work/7937_discovery_S21_branch_chain.json');c=json.loads(cpath.read_text())
assert c['local_completed_unit_pivots']==3 and c['local_source_AXPY_operations']==9 and c['active_raw_sha256']=='4f84b994f6a5644e032155cec8b21cd5e0826b7d54857c0a9529184260308ccc'
assert json.load(open('work/7979_source_E_independent_control_certificate.json'))['status'].startswith('PASS_')
expected=c['active_raw_sha256'];image=c['active_matrix_file'];assert image.endswith('.vinput')
preview=json.load(open('work/7976_actual_source_preconditioner_preview_report.json'))
ops='work/7976_actual_source_preconditioner_preview_accepted_ops.bin.gz';opsha=preview['accepted_ops_raw_sha256']
assert hashlib.sha256(__import__('gzip').open(ops,'rb').read()).hexdigest()==opsha
fd=os.memfd_create('as4_source_E_parent',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
path=f'/proc/self/fd/{fd}'
def run(args,log,timeout=300,inherit=True):
 if time.monotonic()-start>540:raise RuntimeError('bounded driver nine-minute checkpoint guard; no unverified promotion')
 with open(log,'w')as f:subprocess.run(args,pass_fds=[fd]if inherit else(),stdout=f,stderr=subprocess.STDOUT,check=True,timeout=timeout)
run(['work/7967_verify_complete_source_virtual_image',image,'work/7983_parent_complete_image_materialization.json',expected,path],'work/7983_parent_materialize.txt')
v=json.load(open('work/7983_parent_complete_image_materialization.json'))
assert v['raw_sha256']==expected and v['sources']==685 and v['targets']==3 and os.fstat(fd).st_size==v['RAW_bytes']==1366375484
os.lseek(fd,0,os.SEEK_SET);h=hashlib.sha256()
for b in iter(lambda:os.read(fd,1048576),b''):h.update(b)
assert h.hexdigest()==expected;fcntl.fcntl(fd,1033,15);assert fcntl.fcntl(fd,1034)==15;os.lseek(fd,0,os.SEEK_SET)
prefix='/tmp/as4-research/7983_discovery_source_E01';name='7983_discovery_source_E01';child=Path(prefix+'_matrix.bin.zst')
run(['work/7977_source_E',path,ops,prefix,expected,opsha],'work/'+name+'_produce.txt')
R=json.load(open(prefix+'_report.json'));shutil.copy2(prefix+'_report.json','work/'+name+'_producer_certificate.json')
assert R['sources']==685 and R['changed_sources']==96 and R['source_AXPY_summands']==150 and R['output_NN']==preview['predicted_output_NN']==34376555
vc='work/'+name+'_literal_replay';args=['work/7978_source_E',path,ops,str(child),vc,expected,opsha,R['output_raw_sha256'],'verify']
run(args,'work/'+name+'_replay.txt');V=json.load(open(vc+'.json'))
assert V['output_NN']==R['output_NN'] and V['all_targets_unchanged'] and V['actual_changed_source_ZZ']==preview['all_changed_actual_source_ZZ']
record=dict(status='VERIFIED_NONACTIVE_SOURCE_E_CANDIDATE_REMOVED_FOR_ACTUAL_RESTORE',path=str(child),compressed_bytes=child.stat().st_size,compressed_sha256=hashlib.file_digest(child.open('rb'),'sha256').hexdigest(),raw_sha256=R['output_raw_sha256'],durable_parent_image=image)
Path('work/'+name+'_candidate_recovery_reclamation.json').write_text(json.dumps(record,indent=2)+'\n');child.unlink()
wc='work/'+name+'_literal_restore';args[4]=wc;args[-1]='restore';run(args,'work/'+name+'_restore.txt');W=json.load(open(wc+'.json'))
assert W['output_raw_sha256']==R['output_raw_sha256'] and W['output_NN']==R['output_NN'] and W['all_targets_unchanged']
shutil.copy2(ops,prefix+'_trace.bin.gz')
cycle=dict(status='PASS_LOCAL_PROTECTED_SOURCE_E_ALL_CHANGED_AND_UNCHANGED_ACTUAL_CELLS_AND_ACTUAL_RESTORE',index=3,input_prefix=c['active_prefix'],input_matrix_file=image,input_raw_sha256=expected,output_prefix=prefix,output_matrix_file=str(child),output_raw_sha256=R['output_raw_sha256'],literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=opsha,literal_trace_magic='AS4E',literal_trace_version=28,completed_steps=0,source_AXPY_operations=150,source_preconditioned_columns=96,producer_certificate='work/'+name+'_producer_certificate.json',literal_replay_certificate=vc+'.json',literal_restore_certificate=wc+'.json',output_source_count=685,output_rows=R['output_rows'],output_unknown_numerator_terms=R['output_NN'],all_targets_zero=False,all_targets_unchanged=True,all_changed_cell_ZZ_identities=V['actual_changed_source_ZZ'],discovery_only=True,global_verified_Gauss_total_unchanged=160,full_parent_completion_verified=False,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
g=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert g['completed_unit_pivots_from_original_PL_root']==160 and g['active_raw_sha256']==c['full_parent_raw_sha256']
c['cycles'].append(cycle);c.update(active_prefix=prefix,active_raw_sha256=R['output_raw_sha256'],active_matrix_file=str(child),active_matrix_physical_codec='zstd',active_durable_image_file=str(child),active_local_proof=vc+'.json',local_source_AXPY_operations=159,local_completed_unit_pivots=3,parent_complete_source_image_retained=image)
cpath.write_text(json.dumps(c,indent=2)+'\n')
p=Path('research/STATE.json');s=json.loads(p.read_text());s['last_checkpoint'].update(S21_discovery_active_prefix=prefix,S21_discovery_active_raw_sha256=R['output_raw_sha256'],S21_discovery_active_matrix_file=str(child),S21_discovery_local_source_AXPY_operations=159,S21_discovery_local_unit_pivots=3);p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
os.close(fd);print('ACTUAL_SOURCE_E_96_PROTECTED_COLUMNS_150_SUMMANDS_ALL_OUTPUT_AND_ACTUAL_RESTORE_PASS',json.dumps(cycle),flush=True)
