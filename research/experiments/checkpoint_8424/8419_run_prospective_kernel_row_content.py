from pathlib import Path
import json,subprocess,resource,time
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));spec=json.load(open('work/8412_future_kernel_coordinate_count_spec.json'));count=json.load(open('work/8393_current_split_column_count_outcome.json'));assert c['active_raw_sha256']=='cb342b56c37b578d8b6cef6b7f05324e5acbd9e7a1fcd1c533e51a4fddac5a1d' and c['cycles'][-1]['literal_trace_version']==36
assert json.load(open('work/8418_prospective_kernel_content_independent_certificate.json'))['status'].startswith('PASS_');prefix='work/8419_current_prospective_kernel_content'
def limits():resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
start=time.monotonic()
with open(prefix+'_run.txt','w')as log:r=subprocess.run(['work/8417_native',c['active_matrix_file'],'work/8393_current_split_column_count_source_and_unit_witness.bin.gz',spec['h_file'],prefix,c['active_raw_sha256'],count['source_unit_witness_raw_sha256'],spec['h_raw_sha256'],'1464',str(spec['row_B']),str(spec['row_C'])],stdout=log,stderr=subprocess.STDOUT,timeout=330,preexec_fn=limits)
if r.returncode:out=dict(status='FAILED_BOUNDED_PROSPECTIVE_KERNEL_CONTENT_SCAN_NO_MATRIX_OPERATION',returncode=r.returncode,input_raw_sha256=c['active_raw_sha256'])
else:
 out=json.load(open(prefix+'_report.json'));out.update(full_future_Q_content_NN=count['output_NN']+out['full_future_Gamma_to_Q_content_NN_delta'],full_future_Q_content_RAW_bytes=count['output_RAW_bytes']+out['full_future_Gamma_to_Q_content_RAW_bytes_delta'],future_Gamma_raw_sha256=count['output_raw_sha256'],future_Gamma_count_reference='work/8393_current_split_column_count_outcome.json',actual_G_verification_pending=True,actual_Q_and_row_content_division_applied=False,prospective_global_Q_output_hash_not_computed=True)
out['driver_seconds']=time.monotonic()-start;Path(prefix+'_outcome.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
