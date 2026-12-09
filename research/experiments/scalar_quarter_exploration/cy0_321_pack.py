import json
from pathlib import Path
out=[]
for name in ['trans_full_rzero','rzero_equal_slopes','rzero_delta0','rzero_delta0_w0','rzero_delta0_w1','rzero_zero_slopes','rzero_zero_slopes_v0','rzero_zero_slopes_v1']:
 rec=json.loads(Path('work/321_'+name+'_full.json').read_text());rec['name']=name
 if name=='rzero_equal_slopes':rec['patches']=json.loads(Path('work/321_'+name+'_patches.json').read_text())
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_first_net_balanced_zero_flag_excluded_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
