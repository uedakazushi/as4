import json,sympy as s
from pathlib import Path
out=[]
for name in ['N2_trans_axis','N2_axis_K0','N2_axis_D0','N2_axis_w0v1','N2_axis_vw0u1','N2_axis_vw0u1x0','N2_axis_uvw0']:
 rec=json.loads(Path('work/324_'+name+'_full.json').read_text());rec['name']=name
 for field in ['N','C']:rec[field]=[[str(s.cancel(v).expand())for v in row]for row in rec[field]]
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_second_net_transverse_axis_flag_excluded_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
