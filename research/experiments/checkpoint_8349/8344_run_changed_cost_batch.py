from pathlib import Path
import json,subprocess,resource,sys,datetime
index=int(sys.argv[1]);j=json.load(open('work/8344_disjoint_cost_batches.json'));b=j['batches'][index];c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert c['active_raw_sha256']==j['input_raw_sha256'];assert json.load(open('work/8341_changed_column_cost_certificate.json'))['status'].startswith('PASS_');u=json.load(open('work/8331_current_unit_actual_candidates.json'))[0];assert u['input_raw_sha256']==c['active_raw_sha256'];last=datetime.datetime.fromisoformat(json.load(open('research/STATE.json'))['last_checkpoint']['last_successful_push_at_utc']);assert(datetime.datetime.now(datetime.timezone.utc)-last).total_seconds()<1200
prefix='work/8344_cost_batch'+str(index)
def limit():resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
with open(prefix+'_run.txt','w')as log:subprocess.run(['work/8341_native',c['active_matrix_file'],b['file'],u['file'],prefix,c['active_raw_sha256'],b['raw_sha256'],u['raw_sha256'],str(u['source_a']),str(u['pivot_word'])],preexec_fn=limit,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=510)
print('CHANGED_COST_BATCH_COMPLETE',index,json.load(open(prefix+'_report.json')),flush=True)
