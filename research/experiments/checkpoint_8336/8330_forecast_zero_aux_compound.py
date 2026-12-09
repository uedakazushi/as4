"""Count canonical full output without storing a matrix; never a membership proof."""
from pathlib import Path
import sys,json,subprocess,os,time,datetime
candidate_prefix,index,prefix=sys.argv[1],int(sys.argv[2]),sys.argv[3]
assert json.load(open('work/8329_zero_aux_direct_G27_control_certificate.json'))['status'].startswith('PASS_')
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));r=next(x for x in json.load(open(candidate_prefix+'_actual_candidates.json'))if x['index']==index)
assert r['input_raw_sha256']==c['active_raw_sha256'] and json.load(open(candidate_prefix+'_independent_scalar_certificate.json'))['status'].startswith('PASS_')
last=datetime.datetime.fromisoformat(json.load(open('research/STATE.json'))['last_checkpoint']['last_successful_push_at_utc'].replace('Z','+00:00'));assert(datetime.datetime.now(datetime.timezone.utc)-last).total_seconds()<1200
fd=os.memfd_create('as4_count_only_source_pool_compound',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);start=time.monotonic()
try:
 with open(prefix+'_run.txt','w')as log:p=subprocess.run(['work/8328_zero_aux_compound_count',c['active_matrix_file'],r['file'],prefix,c['active_raw_sha256'],r['raw_sha256'],str(r['source_a']),str(r['pivot_word']),f'/proc/self/fd/{fd}'],pass_fds=[fd],stdout=log,stderr=subprocess.STDOUT,timeout=540)
 assert os.fstat(fd).st_size==0
 result=dict(status='FAILED_PARTIAL_COUNT_ONLY_CANDIDATE_NO_OUTPUT_OR_FRONTIER_CHANGE',returncode=p.returncode,input_raw_sha256=c['active_raw_sha256'],matrix_output_bytes=0)
 if p.returncode==0:
  P=json.load(open(prefix+'_report.json'));result=dict(status='PASS_COMPLETE_CANONICAL_COUNT_FORECAST_NO_ACTUAL_OUTPUT_OR_EQUIVALENCE_CLAIM',input_raw_sha256=c['active_raw_sha256'],candidate_prefix=candidate_prefix,candidate_index=index,output_raw_sha256=P['output_raw_sha256'],output_RAW_bytes=P['output_raw_bytes'],output_NN=P['output_unknown_numerator_terms'],output_rows=P['output_rows'],target_rows=P['target_rows'],target_NN=P['target_unknown_numerator_terms'],literal_trace_raw_sha256=P['trace_raw_sha256'],matrix_output_bytes=0,parent_and_full_source_unchanged=True,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 Path(prefix+'_outcome.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
finally:os.close(fd)
