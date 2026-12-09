from pathlib import Path
import json,os,time,subprocess,datetime,shutil
assert json.load(open('work/8105_forecast_and_bounded_compound_controls.json'))['status'].startswith('PASS_')
c=json.load(open('work/7937_discovery_S21_branch_chain.json'));assert c['local_completed_unit_pivots']==10 and c['local_source_AXPY_operations']==367
r=next(x for x in json.load(open('work/8104_actual_compound_candidates.json'))if x['index']==1);assert c['active_raw_sha256']==r['input_raw_sha256'];physical=Path(c['active_matrix_file']);assert physical.suffix=='.zst'and physical.exists()
fd=os.memfd_create('as4_count_only_forecast_zero_output_bytes',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);prefix='/tmp/as4-research/8107_discovery_unit11_count_forecast';start=time.monotonic()
try:
 with open('work/8107_actual_forecast_run.txt','w')as log:p=subprocess.run(['work/8105_count_only_compound_Gauss_forecast',str(physical),r['file'],prefix,r['input_raw_sha256'],r['raw_sha256'],str(r['source_a']),str(r['pivot_word']),f'/proc/self/fd/{fd}'],pass_fds=[fd],stdout=log,stderr=subprocess.STDOUT,timeout=540)
 assert os.fstat(fd).st_size==0
 if p.returncode:
  out=dict(status='FAILED_PARTIAL_COUNT_ONLY_FORECAST_NO_MATRIX_OR_LEDGER_PROMOTION',returncode=p.returncode,input_raw_sha256=r['input_raw_sha256'],matrix_output_bytes=0,seconds=time.monotonic()-start)
 else:
  R=json.load(open(prefix+'_report.json'));shutil.copy2(prefix+'_report.json','work/8107_actual_four_source_G11_count_forecast.json');assert R['output_source_count']==677 and R['completed_steps']==1
  out=dict(status='PASS_COMPLETE_COUNT_ONLY_CANONICAL_NN_RAW_FORECAST_NO_ACTUAL_OUTPUT_OR_EQUIVALENCE_CLAIM',input_raw_sha256=r['input_raw_sha256'],predicted_output_raw_sha256=R['output_raw_sha256'],predicted_output_RAW_bytes=R['output_raw_bytes'],predicted_NN=R['output_unknown_numerator_terms'],predicted_rows=R['output_rows'],target_rows=R['target_rows'],target_NN=R['target_unknown_numerator_terms'],literal_trace_raw_sha256=R['trace_raw_sha256'],literal_trace_file=prefix+'_trace.bin.gz',matrix_output_bytes=0,parent_and_ledger_unchanged=True,physical_compressed_size_not_measured=True,seconds=time.monotonic()-start,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 Path('work/8107_count_only_forecast_outcome.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
finally:os.close(fd)
