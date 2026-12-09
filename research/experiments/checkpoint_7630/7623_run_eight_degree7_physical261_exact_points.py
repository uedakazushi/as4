from pathlib import Path
import json,subprocess
assert json.load(open('work/7622_eight_degree7_point_independent_controls.json'))['status'].startswith('PASS_');P=json.load(open('work/7438_full_actual_nonunit_domain_projection_inverse_binding.json'));prefix='/tmp/as4-research/7623_eight_degree7_physical261_exact_points';assert not Path(prefix+'.json').exists()
with open('work/7623_eight_degree7_physical261_exact_points.txt','w')as f:subprocess.run(['work/7621_eight_degree7_exact_QQ_points',P['child'],prefix,P['child_raw_sha256']],stdout=f,stderr=subprocess.STDOUT,check=True,timeout=900)
