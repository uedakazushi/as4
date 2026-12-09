import json
from pathlib import Path
out=[]
for name in ['trans_d_delta','trans_d_k1','trans_d_k0','trans_d_x0','trans_d_x1']:
 rec=json.loads(Path('work/318_'+name+'_full.json').read_text());rec['name']=name
 if name!='trans_d_delta':rec['patch']=json.loads(Path('work/318_'+name+'_patches.json').read_text())[0]
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_first_net_transverse_axis_flag_excluded_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
