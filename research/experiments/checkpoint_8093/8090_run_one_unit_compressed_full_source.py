from pathlib import Path
import sys,importlib,os,json,time,subprocess,hashlib,shutil,datetime,fcntl
sys.path.insert(0,'work');cache=importlib.import_module('8084_complete_source_compressed_cache_loader')
assert json.load(open('work/8085_compressed_source_IO_controls.json'))['status'].startswith('PASS_')
start=time.monotonic();cpath=Path('work/7937_discovery_S21_branch_chain.json');c=json.loads(cpath.read_text())
assert c['local_completed_unit_pivots']==9 and c['local_source_AXPY_operations']==367 and c['active_raw_sha256']=='31da5af7a6183b482335ad7746c2b6eb59f829ac37ba7cd16dfded021d76e18f'
previous=json.load(open(c['cycles'][-1]['producer_certificate']));n0=previous.get('output_raw_bytes',previous.get('output_RAW_bytes'));expected=c['active_raw_sha256'];ns0=c['cycles'][-1]['output_source_count']
last=datetime.datetime.fromisoformat(json.load(open('research/STATE.json'))['last_checkpoint']['last_successful_push_at_utc'].replace('Z','+00:00'));assert(datetime.datetime.now(datetime.timezone.utc)-last).total_seconds()<1200
parent_physical=Path(c['active_matrix_file']);parent_image=c['active_durable_image_file'];assert parent_physical.suffix=='.zst'and parent_physical.exists()
fd=cache.materialize(str(parent_physical),expected,n0,'work/8090_parent_compressed_cache')
name='8090_discovery_unit10_compressed';prefix='/tmp/as4-research/'+name

def run(args,log,fds,check=True):
 if time.monotonic()-start>1100:raise RuntimeError('bounded checkpoint whole-time guard')
 with open(log,'w')as output:return subprocess.run(args,pass_fds=fds,check=check,stdout=output,stderr=subprocess.STDOUT,timeout=450)

childfd=cache.new_cache()
with cache.alias(fd)as parent:
 q=run(['work/8083_small_pool_Gauss_compressed_output',parent,prefix,expected,'1','32','180',f'/proc/self/fd/{childfd}'],'work/'+name+'_produce.txt',[fd,childfd],False)
 if q.returncode:
  Path('work/'+name+'_failed_compressed_candidate.json').write_text(json.dumps(dict(status='FAILED_UNVERIFIED_COMPRESSED_UNIT_CANDIDATE_PARENT_UNCHANGED',compressed_bytes=os.fstat(childfd).st_size,input_raw_sha256=expected,returncode=q.returncode),indent=2)+'\n');os.close(childfd);os.close(fd);raise RuntimeError('producer failed, inspect retained log; parent ledger unchanged')
 R=json.load(open(prefix+'_report.json'));shutil.copy2(prefix+'_report.json','work/'+name+'_producer_certificate.json');assert R['completed_steps']==1 and R['output_source_count']==ns0-1
 seal=cache.seal_and_check(childfd,R['output_raw_sha256'],R['output_raw_bytes'],'work/'+name+'_producer_seal',meta=dict(sources=ns0-1,targets=3));Path('work/'+name+'_producer_compressed_identity.json').write_text(json.dumps(seal,indent=2)+'\n')
 vc='work/'+name+'_literal_compressed_replay'
 with cache.alias(childfd)as child:run(['work/7986_codec',parent,prefix+'_trace.bin.gz',child,vc,expected,R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],'work/'+name+'_replay.txt',[fd,childfd])
 V=json.load(open(vc+'.json'));assert V['actual_output_cells_exactly_compared']==R['output_cells']
 os.close(childfd);Path('work/'+name+'_actual_compressed_child_deletion.json').write_text(json.dumps(dict(status='ACTUAL_VERIFIED_COMPRESSED_CHILD_CLOSED_BEFORE_FRESH_LITERAL_RESTORATION',raw_sha256=R['output_raw_sha256'],RAW_bytes=R['output_raw_bytes'],compressed_bytes=seal['compressed_bytes'],compressed_sha256=seal['compressed_sha256'],kernel_seals=15,parent_physical_retained=str(parent_physical)),indent=2)+'\n')
 childfd=cache.new_cache(R['output_raw_bytes']);wc='work/'+name+'_literal_compressed_restore'
 run(['work/8083_materialize_trace24_compressed',parent,prefix+'_trace.bin.gz',f'/proc/self/fd/{childfd}',wc,expected,R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],'work/'+name+'_restore.txt',[fd,childfd])
 W=json.load(open(wc+'.json'));assert W['output_raw_sha256']==R['output_raw_sha256']and W['output_cells_restored_without_old_output']==R['output_cells']
 restored=cache.seal_and_check(childfd,R['output_raw_sha256'],R['output_raw_bytes'],'work/'+name+'_restore_seal',meta=dict(sources=ns0-1,targets=3));assert restored['compressed_sha256']==seal['compressed_sha256']
 Path('work/'+name+'_restored_compressed_identity.json').write_text(json.dumps(restored,indent=2)+'\n')
 descriptor='work/8090_unit10_complete_source_image.json';d=dict(kind='literal_unit_trace24_complete_image',parent_image=parent_image,input_raw_sha256=expected,input_RAW_bytes=n0,literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],output_raw_sha256=R['output_raw_sha256'],output_RAW_bytes=R['output_raw_bytes'],sources=R['output_source_count'],targets=3,all_source_and_target_rows_retained=True,actual_full_output_verification=vc+'.json',actual_deleted_compressed_output_restoration=wc+'.json',complete_compressed_cache_loader='work/8084_complete_source_compressed_cache_loader.py');Path(descriptor).write_text(json.dumps(d,indent=2)+'\n')
 with cache.alias(childfd)as child:run(['work/7988_codec',child,'work/8090_after_unit10_fresh_small_numerators',R['output_raw_sha256']],'work/'+name+'_fresh_extraction.txt',[childfd])
 fresh=json.load(open('work/8090_after_unit10_fresh_small_numerators.json'));print('COMPRESSED_UNIT_ALL_OUTPUT_AND_ACTUAL_CHILD_DELETE_RESTORE_PASS',R['output_raw_sha256'],R['output_raw_bytes'],R['output_unknown_numerator_terms'],fresh['known_unit_source_cells'],flush=True)
 # Lossless copy of the already verified compressed memfd, with independent decode.
 final=Path(prefix+'_matrix.bin.zst');temp=Path(str(final)+'.incomplete');snapshot=dict(status='SNAPSHOT_PENDING')
 if shutil.disk_usage('/tmp').free+parent_physical.stat().st_size<restored['compressed_bytes']+32*1024**2:
  snapshot=dict(status='PHYSICAL_CACHE_NOT_COPIED_FREE_SPACE_PARENT_AND_COMPLETE_SOURCE_IMAGE_RETAINED',compressed_bytes=restored['compressed_bytes'],durable_image=descriptor,parent_physical=str(parent_physical))
 else:
  retire=dict(status='OLD_PHYSICAL_PARENT_RECLAIMED_AFTER_ALL_COMPRESSED_P_V_ACTUAL_DELETION_FRESH_W_AND_FRESH_EXTRACTION',path=str(parent_physical),compressed_bytes=parent_physical.stat().st_size,compressed_sha256=hashlib.file_digest(parent_physical.open('rb'),'sha256').hexdigest(),raw_sha256=expected,durable_parent_complete_image=parent_image,durable_child_complete_image=descriptor,verified_child_compressed_sha256=restored['compressed_sha256'],kernel_seals=15)
  Path('work/'+name+'_old_physical_cache_reclamation.json').write_text(json.dumps(retire,indent=2)+'\n');parent_physical.unlink()
  try:
   assert not final.exists()and not temp.exists();os.lseek(childfd,0,os.SEEK_SET)
   with temp.open('xb')as output:
    for block in iter(lambda:os.read(childfd,1048576),b''):
     if shutil.disk_usage('/tmp').free<32*1024**2:raise RuntimeError('compressed snapshot free32MiB guard')
     output.write(block)
   assert temp.stat().st_size==restored['compressed_bytes']and hashlib.file_digest(temp.open('rb'),'sha256').hexdigest()==restored['compressed_sha256']
   run(['work/8083_verify_compressed_full_RAW',str(temp),R['output_raw_sha256'],str(R['output_raw_bytes']),'work/'+name+'_snapshot_decode.json'],'work/'+name+'_snapshot_decode.txt',[])
   # The strict codec infers magic; file need not have the final suffix yet.
   os.replace(temp,final);snapshot=dict(restored);snapshot.update(status='PASS_ALREADY_VERIFIED_COMPRESSED_COPY_FULL_PHYSICAL_SHA_AND_INDEPENDENT_RAW_DECODE',file=str(final))
   snapshot['status']='PASS_ALREADY_VERIFIED_COMPRESSED_COPY_FULL_PHYSICAL_SHA_AND_INDEPENDENT_RAW_DECODE'
  except Exception as error:
   snapshot=dict(status='PHYSICAL_SNAPSHOT_UNAVAILABLE_ALL_MATH_PROOFS_COMPLETE_SOURCE_IMAGE_RETAINED',reason=str(error),durable_image=descriptor)
   if temp.exists():snapshot['partial_compressed_bytes']=temp.stat().st_size;temp.unlink()
 Path('work/'+name+'_snapshot.json').write_text(json.dumps(snapshot,indent=2)+'\n')
 g=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert g['completed_unit_pivots_from_original_PL_root']==160 and g['active_raw_sha256']==c['full_parent_raw_sha256']
 cycle=dict(status='PASS_LOCAL_COMPRESSED_UNIT_BATCH_ALL_ACTUAL_OUTPUT_ZZ_AND_ACTUAL_COMPRESSED_DELETE_FRESH_RESTORE',index=len(c['cycles'])+1,input_prefix=c['active_prefix'],input_matrix_file=parent_image,input_raw_sha256=expected,output_prefix=prefix,output_matrix_file=str(final)if final.exists()else descriptor,output_raw_sha256=R['output_raw_sha256'],literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],literal_trace_magic='AS4T',literal_trace_version=24,completed_steps=1,source_AXPY_operations=0,producer_certificate='work/'+name+'_producer_certificate.json',literal_replay_certificate=vc+'.json',literal_restore_certificate=wc+'.json',output_source_count=R['output_source_count'],output_rows=R['output_rows'],output_unknown_numerator_terms=R['output_unknown_numerator_terms'],all_targets_zero=R['all_targets_zero'],all_changed_cell_ZZ_identities=V['all_changed_cell_ZZ_identities'],fresh_known_unit_source_cells=fresh['known_unit_source_cells'],discovery_only=True,global_verified_Gauss_total_unchanged=160,full_parent_completion_verified=False,durable_complete_source_image=descriptor,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 c['cycles'].append(cycle);c.update(active_prefix=prefix,active_matrix_file=cycle['output_matrix_file'],active_matrix_physical_codec='zstd'if final.exists()else'literal_unit_trace24_complete_image',active_durable_image_file=descriptor,active_raw_sha256=R['output_raw_sha256'],active_local_proof=vc+'.json',local_completed_unit_pivots=10,local_source_AXPY_operations=367,all_targets_zero=R['all_targets_zero']);cpath.write_text(json.dumps(c,indent=2)+'\n')
 p=Path('research/STATE.json');s=json.loads(p.read_text());s['last_checkpoint'].update(S21_discovery_active_prefix=prefix,S21_discovery_active_raw_sha256=R['output_raw_sha256'],S21_discovery_active_matrix_file=cycle['output_matrix_file'],S21_discovery_local_unit_pivots=10,S21_discovery_local_source_AXPY_operations=367);p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
 os.close(fd);os.close(childfd);print('COMPRESSED_UNIT_BATCH_FINAL_PASS',json.dumps(cycle),flush=True)
