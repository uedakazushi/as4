from pathlib import Path
import json,time,datetime,subprocess,hashlib
start=time.monotonic();path=Path('work/7937_discovery_S21_branch_chain.json')
while True:
 c=json.loads(path.read_text())
 if c['local_completed_unit_pivots']==11:break
 assert c['local_completed_unit_pivots']==10 and time.monotonic()-start<300,'G11 completion absent; inspect retained worker logs'
 time.sleep(2)
assert c['local_source_AXPY_operations']==370 and c['active_raw_sha256']=='a5eead43039656fce154ecdfed170078ebc3d45ef4ec5399de70a3bb63a4ae59'
last=c['cycles'][-1];assert last['status'].startswith('PASS_')and last['literal_trace_version']==27 and last['output_source_count']==677
for field in ['literal_replay_certificate','literal_restore_certificate']:assert json.load(open(last[field]))['status'].startswith('PASS_')
physical=Path(c['active_matrix_file']);assert physical.is_file()and physical.suffix=='.zst'
assert json.load(open('work/8113_discovery_unit11_compressed_snapshot.json'))['status'].startswith('PASS_')
assert json.load(open('work/7800_verified_S21_original_L_batch_chain.json'))['completed_unit_pivots_from_original_PL_root']==160
frozen=Path('work/8121_frozen_full_source_parent_ledger.json');assert not frozen.exists();frozen.write_text(json.dumps(c,indent=2)+'\n')
metadata=dict(status='VERIFIED_FULL_SOURCE_PARENT_FROZEN_FOR_SOURCE_SUBSET_CANDIDATE_SELECTION',full_parent_raw_sha256=c['active_raw_sha256'],full_parent_matrix_file=str(physical),full_parent_complete_image=c['active_durable_image_file'],full_parent_sources=677,full_parent_rows=140,full_original_full31_raw_sha256=c['full_parent_raw_sha256'],frozen_complete_source_ledger=str(frozen),frozen_ledger_file_sha256=hashlib.file_digest(frozen.open('rb'),'sha256').hexdigest(),full_parent_Gauss_frontier=11,full_parent_source_AXPY=370,whole_source_module_not_replaced_by_subset=True,utc=datetime.datetime.now(datetime.timezone.utc).isoformat());Path('work/8121_frozen_parent_binding.json').write_text(json.dumps(metadata,indent=2)+'\n')
assert json.load(open('work/8117_weighted_source_selector_controls.json'))['status'].startswith('PASS_')
lastpush=datetime.datetime.fromisoformat(json.load(open('research/STATE.json'))['last_checkpoint']['last_successful_push_at_utc'].replace('Z','+00:00'));assert(datetime.datetime.now(datetime.timezone.utc)-lastpush).total_seconds()<1200
with open('work/8121_weighted_source_pool_run.txt','w')as log:subprocess.run(['work/8117_weighted_GF_source_pool_selector',str(physical),'work/8121_weighted_source_pool',c['active_raw_sha256'],'48'],check=True,stdout=log,stderr=subprocess.STDOUT,timeout=330)
S=json.load(open('work/8121_weighted_source_pool.json'));assert S['input_raw_sha256']==c['active_raw_sha256']and S['targets']==3 and S['selected_sources']>0 and S['full_module_unchanged'];print('LARGE_SOURCE_POOL_CANDIDATE_SELECTED',json.dumps({k:v for k,v in S.items()if k!='source_costs'}),flush=True)
