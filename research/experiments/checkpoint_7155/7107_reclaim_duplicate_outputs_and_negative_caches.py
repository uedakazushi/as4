from pathlib import Path
import hashlib,json,gzip,subprocess,datetime
pairs=[('work/7052_actual_fixed_kappa3_serial_replay_residual.bin.gz','work/7048_actual_fixed_kappa3_unit_prefix_residual.bin.gz','work/7052_actual_fixed_kappa3_replay_comparison.json'),('work/7088_actual_root_operator_trace_residual.bin.gz','work/7067_direct_root_fixed_kappa3_unit_prefix_residual.bin.gz','work/7091_reverse_lift_and_integer_controls.json')]
def sha(p):return hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
def rawsha(p):
 h=hashlib.sha256()
 with gzip.open(p,'rb')as f:
  while b:=f.read(1<<20):h.update(b)
 return h.hexdigest()
removed=[]
for name,keep,binding in pairs:
 p=Path(name);assert not subprocess.check_output(['git','ls-files',name])and subprocess.run(['git','check-ignore','-q',name]).returncode==0
 for root in ['code','research_inputs']:assert subprocess.run(['rg','-l','-F',p.name,root],capture_output=True).returncode==1
 h=rawsha(name);assert h==rawsha(keep);r=json.load(open(binding));assert r['status'].startswith('PASS');removed.append({'path':name,'bytes':p.stat().st_size,'compressed_sha256':sha(name),'raw_sha256':h,'byte_identical_retained':keep,'actual_binding':binding,'regenerate':'Prescribed replay of retained exact native source with saved PV sequence. All original source/native code/PVs and operatortrace retained.'});p.unlink()
for name,binding in [('work/7056_actual_nonminor_target_plus_one.bin','work/7056_actual_nonminor_target_negative.json'),('work/7101_original_root_target_plus_one.bin','work/7101_original_root_target_negative.json')]:
 p=Path(name);assert json.load(open(binding))['status'].startswith('PASS')and not subprocess.check_output(['git','ls-files',name])and subprocess.run(['git','check-ignore','-q',name]).returncode==0
 for root in ['code','research_inputs']:assert subprocess.run(['rg','-l','-F',p.name,root],capture_output=True).returncode==1
 removed.append({'path':name,'bytes':p.stat().st_size,'sha256':sha(name),'actual_negative_binding':binding,'regenerate':'Retained exact mutation helper on unchanged positive matrix and saved same coefficients; add1 to savedactualtargetcoordinate only. All source/control code and positive/negative reports retained.'});p.unlink()
q={'status':'REMOVED_ONLY_PROVEN_BYTE_IDENTICAL_DUPLICATE_OUTPUTS_AND_REGENERABLE_PASSED_NEGATIVE_INPUT_CACHES','at_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'removed':removed,'bytes_reclaimed':sum(x['bytes']for x in removed),'current_primary6985_and_root6886_and_original6319_retained':True,'operator_trace7088_retained':True,'no_frozen_formal_source_or_certificate_changed':True};Path('work/7107_removed_duplicate_and_negative_caches.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'],q['bytes_reclaimed'])
