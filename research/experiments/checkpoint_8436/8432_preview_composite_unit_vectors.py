from pathlib import Path
import json,subprocess,resource,time,shutil
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));p='work/8431_composite_unit';cert=json.load(open(p+'_independent_scalar_certificate.json'));assert cert['input_raw_sha256']==c['active_raw_sha256'];candidates=json.load(open(p+'_actual_candidates.json'));start=time.monotonic();results=[]
def limits():resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
for index in [0,2,4]:
 if shutil.disk_usage('.').free<96*1024**2:results.append(dict(candidate_index=index,status='NOT_RUN_PHYSICAL_RESERVE_96MiB'));break
 C=next(x for x in candidates if x['index']==index);prefix='work/8432_composite_unit'+str(index)+'_full_preview'
 try:
  with open(prefix+'_run.txt','w')as log:r=subprocess.run(['work/8067_native',c['active_matrix_file'],C['file'],prefix,c['active_raw_sha256'],C['raw_sha256'],str(C['source_a']),str(C['pivot_word'])],stdout=log,stderr=subprocess.STDOUT,timeout=180,preexec_fn=limits)
  if r.returncode:result=dict(candidate_index=index,status='FAILED_BOUNDED_FULL_SOURCE_UNIT_PREVIEW',returncode=r.returncode)
  else:result=dict(candidate_index=index,preview_file=prefix+'.json',**json.load(open(prefix+'.json')))
 except Exception as e:result=dict(candidate_index=index,status='FAILED_BOUNDED_FULL_SOURCE_UNIT_PREVIEW',error=str(e))
 results.append(result);print(json.dumps(result),flush=True)
Path('work/8432_composite_unit_full_preview_summary.json').write_text(json.dumps(dict(status='COMPLETE_BOUNDED_COMPOSITE_UNIT_PREVIEW_RUNS_NO_MATRIX_OPERATION',input_raw_sha256=c['active_raw_sha256'],results=results,seconds=time.monotonic()-start),indent=2)+'\n')
