"""Fresh original global source ->817 unit operations ->actual three PL residuals.
No old wrapper or certificate is run or written. No target membership claimed.
"""
from pathlib import Path
from fractions import Fraction
import gzip,hashlib,json,shutil,subprocess,sys,time
started=time.monotonic();root=Path.cwd();base=root/'work/7158_fresh_global_original_L';assert not base.exists();work=base/'work';work.mkdir(parents=True)
for name in ['code','research_inputs','certificates','research']:(base/name).symlink_to(root/name,target_is_directory=True)
parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_three_linear_necessity.json'));hydrated={}
for item in parent['archive_sources']:
 raw=(root/item['archive']).read_bytes();payload=gzip.decompress(raw)if item['gzip']else raw;assert hashlib.sha256(payload).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(payload);hydrated[item['scratch_name']]=item['uncompressed_sha256']
def sha(p):
 with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
for name in ['6673_original_first_I_global_kernel_binding.py','6308_two_parameter_unit_prefix.cpp','6308_two_parameter_unit_prefix_pivots.txt','6309_two_parameter_unit_prefix_stage2_pivots.txt','6316_two_parameter_unit_prefix_stage3_pivots.txt']:
 shutil.copy2(root/'work'/name,work/name);hydrated[name]=sha(work/name)
assert sha(work/'6308_two_parameter_unit_prefix.cpp')==sha(root/'research/experiments/checkpoint_6313/6308_two_parameter_unit_prefix.cpp')
stages=[]
def run(command,label):
 with(work/(label+'.txt')).open('w')as f:p=subprocess.run(list(map(str,command)),cwd=base,stdout=f,stderr=subprocess.STDOUT)
 assert p.returncode==0,(label,p.returncode,str(base));stages.append({'label':label,'seconds':time.monotonic()-started});print('FRESH_GLOBAL_ORIGINAL_L_STAGE',label,stages[-1]['seconds'],flush=True)
run([sys.executable,work/'6673_original_first_I_global_kernel_binding.py'],'uniform_original_N_full_kernel_all_parameters')
run([sys.executable,work/'6300_two_parameter_double_root_original_source.py'],'original_C228_Q15_Pf495_without_L_assumption')
run([sys.executable,work/'6307_export_two_parameter_all_source_raw.py'],'original_all1665_source_and12_Pw_export')
assert sha(work/'6307_two_parameter_original_all_source.bin')=='5688eb4b89048cd78728e6e786c27c3802b6c89ad6705055cd75a486b77f400c'
exe=work/'serial_k_tau_prefix';run(['g++','-O2','-std=c++17','-I/workspace/as4-tools/flint-deps/root/usr/include',work/'6308_two_parameter_unit_prefix.cpp','/workspace/as4-tools/flint-deps/root/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0','-lgmp','-Wl,-rpath,/workspace/as4-tools/flint-deps/root/usr/lib/x86_64-linux-gnu','-o',exe],'compile_serial_k_tau_only_prefix')
defs=[('work/6307_two_parameter_original_all_source.bin','6308_two_parameter_unit_prefix'),('work/6308_two_parameter_unit_prefix_residual.bin','6309_two_parameter_unit_prefix_stage2'),('work/6309_two_parameter_unit_prefix_stage2_residual.bin','6316_two_parameter_unit_prefix_stage3')];reports=[];acc={3000+j:{'QQscalar':Fraction(1),'k_power':0,'tau_power':0}for j in range(12)}
for source,prefix in defs:
 run([exe,source,'work/'+prefix,'900',work/(prefix+'_pivots.txt')],prefix+'_fresh_prescribed_exact_replay')
 report=json.load(open(work/(prefix+'_report.json')));assert report['stop']=='PRESCRIBED_PREFIX_COMPLETE';expected=json.load(open(root/'work'/(prefix+'_report.json')))
 assert report['target_unit_scales']==expected['target_unit_scales']and report['unit_pivots']==expected['unit_pivots']
 assert sha(work/(prefix+'_residual.bin'))==sha(root/'work'/(prefix+'_residual.bin')),('FULL_RESIDUAL_BYTES_MISMATCH',prefix)
 for u in report['target_unit_scales']:
  a=acc[u['key']];a['QQscalar']*=Fraction(u['QQscalar']);a['k_power']+=u['k_power'];a['tau_power']+=u['tau_power']
 reports.append({'prefix':prefix,'unit_pivots':report['unit_pivots'],'residual_sha256':sha(work/(prefix+'_residual.bin')),'all12_target_unit_scales':report['target_unit_scales'],'seconds':report['seconds']})
 previous=base/source;assert previous.is_relative_to(base)and previous.suffix=='.bin';previous.unlink()
composed=[dict(key=key,QQscalar=str(a['QQscalar']),k_power=a['k_power'],tau_power=a['tau_power'])for key,a in sorted(acc.items())]
old=json.load(open(root/'work/6319_composed_three_stage_unit_prefix.json'));assert composed==old['composed_target_unit_scales']
(work/'6319_composed_three_stage_unit_prefix.json').write_text(json.dumps({'composed_target_unit_scales':composed,'total_unit_pivots':817},indent=2)+'\n')
# The trailing tau2 counter-control is unrelated to constructing the exact PL
# residuals; avoid loading a cached candidate family as a mathematical source.
text=(work/'6319_construct_three_L_residual_targets.py').read_text();cut="\nZ=json.load(open('work/6251_";assert cut in text;text=text.split(cut)[0]
text+='\nPath("work/6702_fresh_three_L_residual_binding.json").write_text(json.dumps({"reports":reports,"source_count":ns,"target_keys":[6000,6001,6002]},indent=2)+"\\n")\n';(work/'6702_recombine_fresh_PL_targets.py').write_text(text)
run([sys.executable,work/'6702_recombine_fresh_PL_targets.py'],'fresh_original_L_root_phases_and_composed_Pw_to_PL_targets')
output=work/'6319_three_L_residual_source.bin';assert sha(output)==sha(root/'work/6319_three_L_residual_source.bin')
binding=json.load(open(work/'6702_fresh_three_L_residual_binding.json'));expected=json.load(open(root/'work/6319_three_L_residual_targets.json'));assert binding['reports']==expected['reports']
r={'status':'PASS_ISOLATED_FRESH_ORIGINAL_GLOBAL_N_C_Q_PF_ALL817_K_TAU_UNIT_PIVOTS_ALL12_PW_SCALES_AND_THREE_PL_RESIDUAL_BYTES','hydrated_source_sha256':hydrated,'global_original_N_full_kernel':json.load(open(work/'6673_original_first_I_global_kernel_binding.json')),'original_all228_phase_binding':True,'original_Q15_and_all495_Pf_source_without_L_assumption':True,'raw1665_plus12Pw_sha256':'5688eb4b89048cd78728e6e786c27c3802b6c89ad6705055cd75a486b77f400c','all_three_exact_prefix_replays':reports,'total_k_tau_unit_pivots':sum(d['unit_pivots']for d in reports),'all12_composed_Pw_target_unit_scales':composed,'all_three_original_PL_residual_target_bindings':binding['reports'],'PL_residual_binary_sha256':sha(output),'PL_residual_bytes':output.stat().st_size,'stages':stages,'seconds':time.monotonic()-started,'scope':'Fresh source/prefix/target binding only. The nonzero three PL residuals are not proved to belong to the residual source span; no global original L necessity or AS classification.'}
Path('work/7158_fresh_global_original_L_residual_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
