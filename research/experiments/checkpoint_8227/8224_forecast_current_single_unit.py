from pathlib import Path
import json,subprocess,os,time,datetime
assert json.load(open('work/8177_count_forecast_certificate.json'))['status'].startswith('PASS_')
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert c['candidate_pool_completed_unit_pivots']==8 and c['candidate_pool_source_AXPY_operations']==127
last=datetime.datetime.fromisoformat(json.load(open('research/STATE.json'))['last_checkpoint']['last_successful_push_at_utc'].replace('Z','+00:00'));assert(datetime.datetime.now(datetime.timezone.utc)-last).total_seconds()<1200
prefix='work/8224_current_unit9_count';fd=os.memfd_create('as4_G9_count_only_empty',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);start=time.monotonic()
with open(prefix+'_run.txt','w')as out:
 p=subprocess.run(['work/8176_native',c['active_matrix_file'],prefix,c['active_raw_sha256'],'1','32','120',f'/proc/self/fd/{fd}'],stdout=out,stderr=subprocess.STDOUT,pass_fds=[fd],timeout=330)
assert os.fstat(fd).st_size==0;os.close(fd)
if p.returncode:
 result=dict(status='BOUNDED_G24_FORECAST_FAILURE_NO_OUTPUT_PROMOTION',matrix_FD_bytes=0,returncode=p.returncode,input_raw_sha256=c['active_raw_sha256'],seconds=time.monotonic()-start)
else:
 r=json.load(open(prefix+'_report.json'));result=dict(status='PASS_FULL_CANONICAL_G24_COUNT_ONLY_FORECAST_NO_ACTUAL_OUTPUT_OR_EQUIVALENCE',input_raw_sha256=c['active_raw_sha256'],output_raw_sha256=r['output_raw_sha256'],output_RAW_bytes=r['output_raw_bytes'],output_NN=r['output_unknown_numerator_terms'],output_rows=r['output_rows'],literal_trace_raw_sha256=r['trace_raw_sha256'],target_rows=r['target_rows'],target_NN=r['target_unknown_numerator_terms'],completed_steps=r['completed_steps'],matrix_FD_bytes=0,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
Path('work/8224_current_unit9_count_outcome.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
