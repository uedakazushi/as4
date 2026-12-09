from pathlib import Path
import json,hashlib,datetime
names=['6721_global_L_adaptive_factorized','6734_global_L_factorized_continuation','6738_global_L_target_lookahead','6743_global_L_target_lookahead_continuation']
records=[]
for name in names:
 p=Path('work')/(name+'_factorized.bin');report=Path('work')/(name+'_report.json')
 records.append(dict(prefix='work/'+name,binary_sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest(),bytes=p.stat().st_size,report_sha256=hashlib.file_digest(report.open('rb'),'sha256').hexdigest()))
p=Path('work/6749_current_QQ_unitizer_scan.json');d=json.loads(p.read_text());d['input_compact_source']='work/6743_global_L_target_lookahead_continuation_factorized.bin';d['input_compact_source_sha256']=records[-1]['binary_sha256'];p.write_text(json.dumps(d,indent=2)+'\n')
Path('work/6751_prefix_state_bindings.json').write_text(json.dumps(dict(status='RECORDED_ACTUAL_SAVED_PREFIX_HASHES_NOT_NECESSITY_PROOF',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),states=records),indent=2)+'\n')
print('bound',len(records),'saved prefix states')
