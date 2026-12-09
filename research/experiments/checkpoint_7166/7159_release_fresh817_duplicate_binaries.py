from pathlib import Path
import json,hashlib,datetime,subprocess
r=json.load(open('work/7158_fresh_global_original_L_residual_binding.json'));assert r['status'].startswith('PASS_ISOLATED_FRESH_ORIGINAL_GLOBAL_N_C_Q_PF_ALL817');out=[]
for name,keep in [('6316_two_parameter_unit_prefix_stage3_residual.bin','work/6316_two_parameter_unit_prefix_stage3_residual.bin'),('6319_three_L_residual_source.bin','work/6319_three_L_residual_source.bin')]:
 p=Path('work/7158_fresh_global_original_L/work')/name;assert p.is_file()and not subprocess.check_output(['git','ls-files',str(p)]);h=hashlib.file_digest(p.open('rb'),'sha256').hexdigest();assert h==hashlib.file_digest(open(keep,'rb'),'sha256').hexdigest()
 for root in ['code','research_inputs']:assert subprocess.run(['rg','-l','-F',str(p),root],capture_output=True).returncode==1
 out.append({'path':str(p),'bytes':p.stat().st_size,'sha256':h,'byte_identical_retained':keep});p.unlink()
q={'status':'RELEASED_ONLY_FRESH817_REPLAY_BYTE_IDENTICAL_DUPLICATE_BINARIES_AFTER_NEW_ALL817_SOURCE_PROOF_COMPLETED','at_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'new_fresh_binding':'work/7158_fresh_global_original_L_residual_binding.json','new_fresh_seconds':r['seconds'],'removed':out,'bytes_reclaimed':sum(x['bytes']for x in out),'all_fresh_sources_code_phase_reports_and_logs_retained':True};Path('work/7159_fresh817_duplicate_release.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'],q['bytes_reclaimed'])
