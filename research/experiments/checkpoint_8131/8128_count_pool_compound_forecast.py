from pathlib import Path
import json,os,subprocess,time,shutil,datetime
assert json.load(open('work/8105_forecast_and_bounded_compound_controls.json'))['status'].startswith('PASS_')
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert c['candidate_pool_completed_unit_pivots']==2 and c['candidate_pool_source_AXPY_operations']==0
r=next(x for x in json.load(open('work/8127_pool_actual_compound_candidates.json'))if x['index']==0);assert r['input_raw_sha256']==c['active_raw_sha256'];assert json.load(open('work/8127_pool_compound0_preview.json'))['constructed_source_terms']==57585
last=datetime.datetime.fromisoformat(json.load(open('research/STATE.json'))['last_checkpoint']['last_successful_push_at_utc'].replace('Z','+00:00'));assert(datetime.datetime.now(datetime.timezone.utc)-last).total_seconds()<1200
fd=os.memfd_create('as4_candidate_pool_count_forecast_no_matrix',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);prefix='work/8128_pool_four_source_count_forecast';start=time.monotonic()
try:
 with open('work/8128_actual_count_forecast.txt','w')as log:p=subprocess.run(['work/8105_count_only_compound_Gauss_forecast',c['active_matrix_file'],r['file'],prefix,r['input_raw_sha256'],r['raw_sha256'],str(r['source_a']),str(r['pivot_word']),f'/proc/self/fd/{fd}'],pass_fds=[fd],stdout=log,stderr=subprocess.STDOUT,timeout=540)
 assert os.fstat(fd).st_size==0
 out=dict(status='FAILED_PARTIAL_SUBSET_COUNT_FORECAST_PARENT_UNCHANGED',returncode=p.returncode,matrix_output_bytes=0,input_raw_sha256=r['input_raw_sha256'])
 if p.returncode==0:
  R=json.load(open(prefix+'_report.json'));out=dict(status='PASS_COMPLETE_SOURCE_SUBSET_COUNT_FORECAST_NOT_AN_ACTUAL_OUTPUT_OR_MEMBERSHIP_CERTIFICATE',input_raw_sha256=r['input_raw_sha256'],output_raw_sha256=R['output_raw_sha256'],output_RAW_bytes=R['output_raw_bytes'],output_NN=R['output_unknown_numerator_terms'],output_rows=R['output_rows'],target_rows=R['target_rows'],target_NN=R['target_unknown_numerator_terms'],literal_trace_raw_sha256=R['trace_raw_sha256'],matrix_output_bytes=0,full_parent_and_candidate_pool_ledger_unchanged=True,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 Path('work/8128_pool_count_forecast_outcome.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
finally:os.close(fd)
