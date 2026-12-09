from pathlib import Path
import sys,importlib,os,json,hashlib,subprocess,shutil,time,datetime
sys.path.insert(0,'work');loader=importlib.import_module('7993_complete_source_cache_loader')
start=time.monotonic();cpath=Path('work/7937_discovery_S21_branch_chain.json');c=json.loads(cpath.read_text())
assert c['local_completed_unit_pivots']==4 and c['local_source_AXPY_operations']==159
assert json.load(open('work/8007_RAW_multi_source_independent_certificate.json'))['status'].startswith('PASS_')
candidate=json.load(open('work/8002_four_source_unit_candidate_scalars.json'))[0];expected=c['active_raw_sha256'];assert expected==candidate['input_raw_sha256']
for i in range(2):
 p=Path('/tmp/as4-research/8004_case'+str(i)+'_preview.json');shutil.copy2(p,'work/'+p.name)
preview=json.load(open('work/8004_case0_preview.json'));assert preview['total_target_terms_after']<json.load(open('work/8004_case1_preview.json'))['total_target_terms_after']
parent_physical=Path(c['active_matrix_file']);parent_image='work/8002_unit04_complete_source_image.json'
fd=loader.materialize(str(parent_physical),expected,1272477954,'work/8008_parent_physical_cache')
childfd=loader.new_cache(2*1024**3-1)
prefix='/tmp/as4-research/8008_discovery_four_source_unit05';name='8008_discovery_four_source_unit05'
def run(args,log,fds):
 if time.monotonic()-start>900:raise RuntimeError('fifteen-minute bounded checkpoint guard; no unverified promotion')
 with open(log,'w')as out:subprocess.run(args,pass_fds=fds,check=True,stdout=out,stderr=subprocess.STDOUT,timeout=300)
run(['work/8005_native',f'/proc/self/fd/{fd}',candidate['file'],prefix,expected,candidate['raw_sha256'],str(candidate['source_a']),str(candidate['pivot_word']),f'/proc/self/fd/{childfd}'],'work/'+name+'_produce.txt',[fd,childfd])
R=json.load(open(prefix+'_report.json'));shutil.copy2(prefix+'_report.json','work/'+name+'_producer_certificate.json')
assert R['output_source_count']==683 and R['source_axpy_operations']==3 and R['completed_steps']==1
assert R['target_unknown_numerator_terms']==[r['terms_after']for r in preview['target_previews']]
loader.seal_and_check(childfd,R['output_raw_sha256'],R['output_raw_bytes'])
vc='work/'+name+'_literal_RAW_replay'
run(['work/7958_codec',f'/proc/self/fd/{fd}',prefix+'_trace.bin.gz',f'/proc/self/fd/{childfd}',vc,expected,R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],'work/'+name+'_replay.txt',[fd,childfd])
V=json.load(open(vc+'.json'));assert V['actual_output_cells_exactly_compared']==R['output_cells']and V['actual_source_AXPY_integer_cell_identities']==R['producer_AXPY_column_ZZ_checks']and V['actual_Gaussian_changed_cell_ZZ_identities']==R['Gaussian_changed_cells_pending_full_ZZ_replay']
Path('work/'+name+'_actual_RAW_child_deletion.json').write_text(json.dumps(dict(status='VERIFIED_ACTUAL_RAW_MEMFD_CHILD_CLOSED_ALL_PARENT_REFERENCES_BEFORE_FRESH_RESTORATION',raw_sha256=R['output_raw_sha256'],raw_bytes=R['output_raw_bytes'],seals=15,source_physical_parent_retained=str(parent_physical)),indent=2)+'\n')
os.close(childfd);childfd=loader.new_cache(R['output_raw_bytes'])
wc='work/'+name+'_literal_RAW_restore'
run(['work/8006_native',f'/proc/self/fd/{fd}',prefix+'_trace.bin.gz',f'/proc/self/fd/{childfd}',wc,expected,R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],'work/'+name+'_restore.txt',[fd,childfd])
W=json.load(open(wc+'.json'));assert W['output_raw_sha256']==R['output_raw_sha256']and W['output_cells_restored_without_old_output']==R['output_cells']
loader.seal_and_check(childfd,R['output_raw_sha256'],R['output_raw_bytes'])
descriptor='work/8008_unit05_complete_source_image.json'
d=dict(kind='literal_multi_source_trace27_complete_image',parent_image=parent_image,input_raw_sha256=expected,input_RAW_bytes=1272477954,literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],output_raw_sha256=R['output_raw_sha256'],output_RAW_bytes=R['output_raw_bytes'],sources=683,targets=3,all_source_and_target_rows_retained=True,actual_full_output_verification=vc+'.json',actual_deleted_RAW_output_restoration=wc+'.json')
Path(descriptor).write_text(json.dumps(d,indent=2)+'\n')
# The retained original base and the complete parent/child operator images survive.
retire=dict(status='OLD_PHYSICAL_PARENT_RECLAIMED_ONLY_AFTER_ALL_RAW_OUTPUT_VERIFICATION_AND_ACTUAL_RAW_RESTORE',path=str(parent_physical),compressed_bytes=parent_physical.stat().st_size,compressed_sha256=hashlib.file_digest(parent_physical.open('rb'),'sha256').hexdigest(),raw_sha256=expected,durable_parent_complete_image=parent_image,durable_child_complete_image=descriptor,child_live_RAW_kernel_seals=15)
Path('work/'+name+'_old_physical_cache_reclamation.json').write_text(json.dumps(retire,indent=2)+'\n');parent_physical.unlink()
final=Path(prefix+'_matrix.bin.zst');temp=Path(str(final)+'.incomplete');snapshot=dict(status='SNAPSHOT_PENDING')
try:
 assert not final.exists()and not temp.exists()
 os.lseek(childfd,0,os.SEEK_SET)
 with temp.open('xb')as output:
  p=subprocess.Popen(['zstd','-9','--long=27','--check','--single-thread','-c'],stdin=subprocess.PIPE,stdout=output)
  try:
   for block in iter(lambda:os.read(childfd,1048576),b''):
    if shutil.disk_usage('/tmp').free<32*1024*1024:raise RuntimeError('snapshot free32MiB guard')
    p.stdin.write(block)
   p.stdin.close();assert p.wait()==0
  except BaseException:p.kill();p.wait();raise
 p=subprocess.Popen(['zstd','-d','-c',str(temp)],stdout=subprocess.PIPE);h=hashlib.sha256();n=0
 for block in iter(lambda:p.stdout.read(1048576),b''):h.update(block);n+=len(block)
 assert p.wait()==0 and h.hexdigest()==R['output_raw_sha256']and n==R['output_raw_bytes']
 os.replace(temp,final);snapshot=dict(status='PASS_COMPLETE_SNAPSHOT_ALL_RAW_SHA_AND_ZSTD_CHECKSUM',file=str(final),compressed_bytes=final.stat().st_size,compressed_sha256=hashlib.file_digest(final.open('rb'),'sha256').hexdigest(),raw_sha256=R['output_raw_sha256'])
except Exception as error:
 snapshot=dict(status='PHYSICAL_SNAPSHOT_UNAVAILABLE_COMPLETE_SOURCE_IMAGE_AND_ALL_MATHEMATICAL_PROOFS_RETAINED',reason=str(error),durable_image=descriptor)
 if temp.exists():snapshot['partial_compressed_bytes']=temp.stat().st_size;temp.unlink()
Path('work/'+name+'_snapshot.json').write_text(json.dumps(snapshot,indent=2)+'\n')
g=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert g['completed_unit_pivots_from_original_PL_root']==160 and g['active_raw_sha256']==c['full_parent_raw_sha256']
cycle=dict(status='PASS_LOCAL_FOUR_SOURCE_UNIT_RAW_ALL_ACTUAL_OUTPUT_CELLS_AND_ACTUAL_RAW_DELETE_RESTORE',index=len(c['cycles'])+1,input_prefix=c['active_prefix'],input_matrix_file=parent_image,input_raw_sha256=expected,output_prefix=prefix,output_matrix_file=str(final)if final.exists()else descriptor,output_raw_sha256=R['output_raw_sha256'],literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],literal_trace_magic='AS4T',literal_trace_version=27,completed_steps=1,source_AXPY_operations=3,producer_certificate='work/'+name+'_producer_certificate.json',literal_replay_certificate=vc+'.json',literal_restore_certificate=wc+'.json',output_source_count=683,output_rows=R['output_rows'],output_unknown_numerator_terms=R['output_unknown_numerator_terms'],all_targets_zero=R['all_targets_zero'],all_changed_cell_ZZ_identities=V['all_changed_cell_ZZ_identities'],discovery_only=True,global_verified_Gauss_total_unchanged=160,full_parent_completion_verified=False,RAW_matrix_io='plain_AS4V21_inherited_kernel_sealed_memfd_SHA_and_EOF_checked_gzip_trace_CRC_checked',durable_complete_source_image=descriptor,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
c['cycles'].append(cycle);c.update(active_prefix=prefix,active_matrix_file=cycle['output_matrix_file'],active_matrix_physical_codec='zstd'if final.exists()else'literal_multi_source_trace27_complete_image',active_durable_image_file=descriptor,active_raw_sha256=R['output_raw_sha256'],active_local_proof=vc+'.json',local_completed_unit_pivots=5,local_source_AXPY_operations=162,all_targets_zero=R['all_targets_zero']);cpath.write_text(json.dumps(c,indent=2)+'\n')
p=Path('research/STATE.json');s=json.loads(p.read_text());s['last_checkpoint'].update(S21_discovery_active_prefix=prefix,S21_discovery_active_raw_sha256=R['output_raw_sha256'],S21_discovery_active_matrix_file=cycle['output_matrix_file'],S21_discovery_local_unit_pivots=5,S21_discovery_local_source_AXPY_operations=162);p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
os.close(fd);os.close(childfd);print('LOCAL_FOUR_SOURCE_UNIT5_ALL_RAW_OUTPUT_AND_ACTUAL_RAW_RESTORE_PASS',json.dumps(cycle),flush=True)
