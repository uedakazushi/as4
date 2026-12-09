from pathlib import Path
import json,subprocess
assert json.load(open('work/7511_five_new_point_independent_controls.json'))['status'].startswith('PASS_')
P=json.load(open('work/7438_full_actual_nonunit_domain_projection_inverse_binding.json'));prefix='/tmp/as4-research/7513_five_new_physical261_exact_points'
assert not Path(prefix+'.json').exists(),'Already complete: bind/reuse instead of rerunning'
with open('work/7513_five_new_physical261_exact_points.txt','w')as f:subprocess.run(['work/7510_five_more_exact_QQ_points',P['child'],prefix,P['child_raw_sha256']],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=600)
