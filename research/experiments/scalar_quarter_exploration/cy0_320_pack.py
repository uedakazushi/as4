import json
from pathlib import Path
out=[]
for name in ['trans_bd_full','trans_bd_K0','trans_bd_D0','trans_bd_w0v1','trans_bd_wv0y1','trans_bd_wvy0']:
 rec=json.loads(Path('work/320_'+name+'_full.json').read_text());rec['name']=name
 if name not in['trans_bd_full','trans_bd_K0']:rec['patches']=json.loads(Path('work/320_'+name+'_patches.json').read_text())
 if name=='trans_bd_w0v1':rec['patches']+=json.loads(Path('work/320_'+name+'_extra_patch.json').read_text())
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_first_net_mixed_transverse_flag_excluded_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
