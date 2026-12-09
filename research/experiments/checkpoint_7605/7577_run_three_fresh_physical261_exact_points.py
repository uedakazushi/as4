from pathlib import Path
import json,subprocess
assert json.load(open('work/7576_three_fresh_point_independent_controls.json'))['status'].startswith('PASS_');P=json.load(open('work/7438_full_actual_nonunit_domain_projection_inverse_binding.json'));prefix='/tmp/as4-research/7577_three_fresh_physical261_exact_points';assert not Path(prefix+'.json').exists()
with open('work/7577_three_fresh_physical261_exact_points.txt','w')as f:subprocess.run(['work/7575_three_fresh_exact_QQ_points',P['child'],prefix,P['child_raw_sha256']],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=900)
