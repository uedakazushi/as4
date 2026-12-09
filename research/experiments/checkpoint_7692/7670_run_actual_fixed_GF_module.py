from pathlib import Path
import json,subprocess,time
r=json.load(open('work/7666_actual_fixed_GF_matrix_independent_point_binding.json'));assert r['status'].startswith('PASS_')
c=json.load(open('work/7668_independent_localized_module_control_certificate.json'));assert c['status'].startswith('PASS_')
start=time.monotonic();prefix='/tmp/as4-research/7670_actual_fixed_kappa5_GF_module_p1000000007'
with open('work/7670_actual_fixed_GF_module.txt','w')as f:
 p=subprocess.run(['work/7667_fixed_GF_source_image_weak_popov','/tmp/as4-research/7665_fixed_kappa5_GF_p1000000007_matrix.bin.gz',prefix,r['matrix_raw_sha256']],stdout=f,stderr=subprocess.STDOUT)
assert p.returncode==0,p.returncode
out=json.load(open(prefix+'_report.json'));out['independent_input_binding']='work/7666_actual_fixed_GF_matrix_independent_point_binding.json';out['independent_small_controls']='work/7668_independent_localized_module_control_certificate.json';out['wall_seconds']=time.monotonic()-start
Path('work/7670_actual_fixed_kappa5_GF_source_image_report.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['target_membership_over_localized_finite_field'],out['saturated_index_degree'],flush=True)
