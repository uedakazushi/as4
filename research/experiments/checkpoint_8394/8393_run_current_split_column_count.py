from pathlib import Path
import json,subprocess,os,resource,datetime,time
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));f=json.load(open('work/8393_current_functional_binding_certificate.json'));assert c['active_raw_sha256']==f['input_raw_sha256'] and(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(10,771)
for p in ['work/8388_functional_count_independent_certificate.json','work/8389_functional_scan_control_certificate.json']:assert json.load(open(p))['status'].startswith('PASS_')
last=datetime.datetime.fromisoformat(json.load(open('research/STATE.json'))['last_checkpoint']['last_successful_push_at_utc'].replace('Z','+00:00'));assert(datetime.datetime.now(datetime.timezone.utc)-last).total_seconds()<1200
prefix='work/8393_current_split_column_count';fd=os.memfd_create('as4_functional_count_empty_output',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);start=time.monotonic()
def limits():resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
try:
 with open(prefix+'_run.txt','w')as log:r=subprocess.run(['work/8387_native',c['active_matrix_file'],f['source_donor_file'],f['functional_file'],prefix,c['active_raw_sha256'],f['source_donor_raw_sha256'],f['functional_raw_sha256'],str(f['source']),f'/proc/self/fd/{fd}'],pass_fds=[fd],stdout=log,stderr=subprocess.STDOUT,timeout=510,preexec_fn=limits)
 assert os.fstat(fd).st_size==0
 if r.returncode:out=dict(status='FAILED_BOUNDED_FUNCTIONAL_COUNT_PARENT_LEDGER_UNCHANGED',returncode=r.returncode,input_raw_sha256=c['active_raw_sha256'],actual_module_operation_applied=False,matrix_output_bytes=0)
 else:
  out=json.load(open(prefix+'_report.json'));assert out['input_raw_sha256']==c['active_raw_sha256'] and out['matrix_output_bytes']==0;out.update(actual_module_operation_applied=False,within_existing_actual_logical4GiB_limit=out['output_RAW_bytes']<=4*1024**3,strict_NN_RAW_decrease=out['output_NN']<out['input_NN']and out['output_RAW_bytes']<out['input_RAW_bytes'],binding_certificate='work/8393_current_functional_binding_certificate.json')
except Exception as e:
 out=dict(status='FAILED_BOUNDED_FUNCTIONAL_COUNT_PARENT_LEDGER_UNCHANGED',error=str(e),input_raw_sha256=c['active_raw_sha256'],actual_module_operation_applied=False,matrix_output_bytes=os.fstat(fd).st_size)
finally:os.close(fd)
assert json.load(open('work/8121_sparse_source_candidate_chain.json'))['active_raw_sha256']==c['active_raw_sha256'];out['driver_seconds']=time.monotonic()-start;Path(prefix+'_outcome.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True)
