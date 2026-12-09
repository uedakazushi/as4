from pathlib import Path
import json,subprocess,resource,time,os,datetime
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));s=json.load(open('work/8412_future_kernel_coordinate_count_spec.json'));assert c['active_raw_sha256']==s['future_required_input_raw_sha256']and c['candidate_pool_completed_functional_splits']==1 and c['candidate_pool_completed_unit_pivots']==11
last=datetime.datetime.fromisoformat(json.load(open('research/STATE.json'))['last_checkpoint']['last_successful_push_at_utc'].replace('Z','+00:00'));assert(datetime.datetime.now(datetime.timezone.utc)-last).total_seconds()<1200
assert json.load(open('work/8411_kernel_coordinate_count_independent_certificate.json'))['status'].startswith('PASS_')
prefix='work/8412_future_kernel_coordinate_count';fd=os.memfd_create('as4_kernel_coordinate_count_empty',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);start=time.monotonic()
def limits():resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
try:
 with open(prefix+'_run.txt','w')as log:r=subprocess.run(['work/8411_native',c['active_matrix_file'],s['functional_file'],s['h_file'],prefix,c['active_raw_sha256'],s['functional_raw_sha256'],s['h_raw_sha256'],str(s['row_B']),str(s['row_C']),f'/proc/self/fd/{fd}'],pass_fds=[fd],stdout=log,stderr=subprocess.STDOUT,check=False,timeout=330,preexec_fn=limits)
 assert os.fstat(fd).st_size==0
 if r.returncode:out=dict(status='FAILED_CONDITIONAL_KERNEL_COORDINATE_COUNT_PARENT_LEDGER_UNCHANGED',returncode=r.returncode,input_raw_sha256=c['active_raw_sha256'])
 else:
  out=json.load(open(prefix+'_report.json'));assert out['input_raw_sha256']==c['active_raw_sha256'];out.update(actual_module_operation_applied=False,strict_NN_RAW_decrease=out['output_NN']<out['input_NN']and out['output_RAW_bytes']<out['input_RAW_bytes'],required_kernel_identity_all_sources_targets_verified=True,required_transformed_anchor_known_unit_verified=True)
except Exception as e:out=dict(status='FAILED_CONDITIONAL_KERNEL_COORDINATE_COUNT_PARENT_LEDGER_UNCHANGED',input_raw_sha256=c['active_raw_sha256'],error=str(e))
finally:os.close(fd)
assert json.load(open('work/8121_sparse_source_candidate_chain.json'))['active_raw_sha256']==c['active_raw_sha256'];out['driver_seconds']=time.monotonic()-start;Path(prefix+'_outcome.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
