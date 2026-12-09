from pathlib import Path
import json,subprocess
assert json.load(open('work/7369_multiple_exact_point_controls.json'))['status'].startswith('PASS_')
p=json.load(open('work/7328_full_actual_three_unit_projection_inverse_binding.json'));prefix='work/7370_actual_five_exact_points'
with open(prefix+'.txt','w')as log:subprocess.run(['work/7368_multiple_exact_QQ_points',p['child'],prefix,p['child_raw_sha256']],stdout=log,stderr=subprocess.STDOUT,check=True,timeout=900)
