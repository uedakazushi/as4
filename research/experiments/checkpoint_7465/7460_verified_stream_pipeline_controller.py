from pathlib import Path
import json,os,threading,hashlib,subprocess,time,sys
configpath=sys.argv[1];C=json.load(open(configpath));prefix=Path(C['prefix']);P0=json.load(open(C['prepass_prefix']+'_report.json'));assert P0['status'].startswith('PASS_')and P0['parent_raw_sha256']==C['parent_raw_sha256']and P0['virtual_source_raw_sha256']==C['virtual_source_raw_sha256'];lambdafile=C['prepass_prefix']+'_multipliers.bin.gz';started=time.monotonic();base=Path('/tmp/as4-research');base.mkdir(exist_ok=True);fifoP=base/(prefix.name+'_producer_child_fifo.gz');fifoI=base/(prefix.name+'_inverse_child_fifo.gz');fifoR=base/(prefix.name+'_parent_inverse_fifo.gz');temporary=Path(str(prefix)+'_factorized.bin.gz.incomplete');final=Path(str(prefix)+'_factorized.bin.gz');assert not final.exists()and not final.is_symlink()and not temporary.exists()and not temporary.is_symlink()
for p in [fifoP,fifoI,fifoR]:assert not p.exists();os.mkfifo(p,0o600)
temporary.symlink_to(fifoP);childdigest={};parentdigest={};processes=[];logs=[]
def teechild():
 try:
  h=hashlib.sha256();n=0
  with fifoP.open('rb',buffering=0)as r,fifoI.open('wb',buffering=0)as w:
   while b:=r.read(65536):
    h.update(b);n+=len(b);view=memoryview(b);at=0
    while at<len(view):
     written=w.write(view[at:]);assert written;at+=written
  childdigest.update(sha256=h.hexdigest(),bytes=n)
 except BaseException as e:childdigest['error']=repr(e)
def hashparent():
 try:
  h=hashlib.sha256();n=0
  with fifoR.open('rb',buffering=0)as f:
   while b:=f.read(65536):h.update(b);n+=len(b)
  parentdigest.update(sha256=h.hexdigest(),bytes=n)
 except BaseException as e:parentdigest['error']=repr(e)
threads=[threading.Thread(target=teechild,daemon=True),threading.Thread(target=hashparent,daemon=True)]
for thread in threads:thread.start()
try:
 ilog=open(str(prefix)+'_inverse.txt','w');plog=open(str(prefix)+'_forward.txt','w');logs.extend([ilog,plog]);inverse_report=str(prefix)+'_inverse_native.json';inverse=subprocess.Popen(['work/7459_streamed_child_redundant_inverse',str(fifoI),C['virtual_source_file'],lambdafile,str(C['pivot_row']),str(fifoR),inverse_report,'-',C['virtual_source_raw_sha256'],P0['multipliers_raw_sha256']],stdout=ilog,stderr=subprocess.STDOUT);processes.append(inverse);producer=subprocess.Popen([C.get('producer_executable','work/7449_stream_redundant_known_unit_source_projection'),C['parent_file'],C['virtual_source_file'],str(C['pivot_row']),str(prefix),C['parent_raw_sha256'],C['virtual_source_raw_sha256']],stdout=plog,stderr=subprocess.STDOUT);processes.append(producer);nextlog=30
 while any(p.poll()is None for p in processes):
  if any(p.poll()is not None and p.returncode!=0 for p in processes):raise RuntimeError('NATIVE_PIPELINE_PROCESS_FAILED '+str([p.poll()for p in processes]))
  if 'error'in childdigest or'error'in parentdigest:raise RuntimeError('PIPELINE_STREAM_THREAD_ERROR '+str([childdigest,parentdigest]))
  elapsed=time.monotonic()-started
  if elapsed>C.get('timeout_seconds',2400):raise TimeoutError('PIPELINE_BUDGET_EXCEEDED')
  if elapsed>=nextlog:
   print('PIPELINE_ACTIVE_SECONDS',round(elapsed),'producer_rc',producer.poll(),'inverse_rc',inverse.poll(),flush=True);nextlog+=30
  time.sleep(1)
 assert all(p.wait()==0 for p in processes)
 for thread in threads:thread.join(20)
 assert not any(t.is_alive()for t in threads)and'error'not in childdigest and'error'not in parentdigest,(childdigest,parentdigest)
 for log in logs:log.close()
 F=json.load(open(str(prefix)+'_report.json'));I=json.load(open(inverse_report));assert F['parent_input_raw_sha256']==C['parent_raw_sha256']and F['parent_input_raw_bytes']==C['parent_raw_bytes'];assert F['output_raw_sha256']==I['child_raw_sha256'];assert I['raw_sha256']==C['parent_raw_sha256']and I['raw_bytes']==C['parent_raw_bytes'];assert parentdigest['sha256']==C['parent_compressed_sha256']and parentdigest['bytes']==C['parent_compressed_bytes'];assert F['virtual_source_raw_sha256']==I['virtual_source_raw_sha256']==C['virtual_source_raw_sha256'];assert F['multipliers_raw_sha256']==I['multipliers_raw_sha256']==P0['multipliers_raw_sha256']and F['multipliers_raw_bytes']==P0['multipliers_raw_bytes'];assert F['all_original_source_columns_retained_including_zero']and F['sources_stored']==P0['sources']and F['targets']==P0['targets'];assert F['actual_target_plusone_rejections']==P0['targets']
 if C.get('expected_virtual_child_raw_sha256'):assert F['output_raw_sha256']==C['expected_virtual_child_raw_sha256'],'PINNED_VIRTUAL_CHILD_RAW_SHA_MISMATCH'
 report=dict(status='PASS_STREAMED_REDUNDANT_UNIT_SOURCE_ENTIRE_ACTUAL_FORWARD_AND_PARENT_RAW_GZIP_BYTE_INVERSE_CHILD_NOT_MATERIALIZED',parent_file=C['parent_file'],parent_raw_sha256=I['raw_sha256'],parent_raw_bytes=I['raw_bytes'],parent_compressed_sha256=parentdigest['sha256'],parent_compressed_bytes=parentdigest['bytes'],virtual_child_raw_sha256=F['output_raw_sha256'],virtual_child_raw_bytes=F['output_raw_bytes'],virtual_child_compressed_sha256=childdigest['sha256'],virtual_child_compressed_bytes=childdigest['bytes'],child_not_materialized=True,child_SHA_recorded_independently_by_producer_and_inverse_equal=True,complete_prepass_and_producer_multiplier_RAW_equal=True,physical_parent_must_be_retained=True,forward_native=F,inverse_native=I,config=configpath,config_sha256=hashlib.file_digest(open(configpath,'rb'),'sha256').hexdigest(),seconds=time.monotonic()-started,scope='Exact stream and arithmetic certificate. Source-module equivalence additionally uses the independently verified virtual-source original-generator membership certificate. Virtual child has no full cache; the physical parent is required. Not a classification claim.');binding=str(prefix)+'_pipeline_binding.json';Path(binding).write_text(json.dumps(report,indent=2)+'\n')
 manifest=dict(schema='as4-factorized-virtual-matrix-v1',kind='redundant_known_unit_source_projection',sources_stored=F['sources_stored'],nonzero_sources=F['nonzero_sources'],targets=F['targets'],logical_rows=F['remaining_rows'],target_rows=F['target_rows'],all_targets_zero=F['all_targets_zero'],logical_raw_sha256=F['output_raw_sha256'],logical_raw_bytes=F['output_raw_bytes'],logical_gzip1_sha256=childdigest['sha256'],logical_gzip1_bytes=childdigest['bytes'],physical_child_cache_present=False,physical_base_file_required=C['parent_file'],physical_base_raw_sha256=C['parent_raw_sha256'],physical_base_compressed_sha256=C['parent_compressed_sha256'],physical_base_compressed_bytes=C['parent_compressed_bytes'],virtual_source_file=C['virtual_source_file'],virtual_source_raw_sha256=C['virtual_source_raw_sha256'],multipliers_file=lambdafile,multipliers_raw_sha256=P0['multipliers_raw_sha256'],pivot_row=C['pivot_row'],all_original_source_keys_retained=True,all_values_unscaled=True,full_stream_inverse_binding=binding,source_membership_certificates=C.get('source_membership_certificates',[]),physical_base_must_not_be_deleted=True,scope='Verified virtual matrix, not a materialized .bin.gz. Selected rows/columns or finite points must be computed by applying the saved exact operator to the physical base. No full classification claim.');Path(str(prefix)+'_verified_virtual_matrix.json').write_text(json.dumps(manifest,indent=2)+'\n');print(report['status'],'logical_RAW_bytes',F['output_raw_bytes'],'logical_gzip_bytes',childdigest['bytes'],'seconds',report['seconds'],flush=True)
except BaseException as error:
 for p in processes:
  if p.poll()is None:p.terminate()
 for p in processes:
  try:p.wait(timeout=10)
  except subprocess.TimeoutExpired:p.kill();p.wait()
 for thread in threads:thread.join(1)
 failure=dict(status='UNVERIFIED_STREAM_PIPELINE_FAILED_NO_VIRTUAL_CHILD_ADOPTED',error=repr(error),process_returncodes=[p.poll()for p in processes],child_stream=childdigest,parent_stream=parentdigest,seconds=time.monotonic()-started,physical_parent_untouched=True);Path(str(prefix)+'_pipeline_failure.json').write_text(json.dumps(failure,indent=2)+'\n');raise
finally:
 for log in logs:
  if not log.closed:log.close()
 for p in [temporary,final]:
  if p.is_symlink()and p.readlink()==fifoP:p.unlink()
 for p in [fifoP,fifoI,fifoR]:
  if p.exists()and p.is_fifo():p.unlink()
