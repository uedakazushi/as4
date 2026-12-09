import json
from pathlib import Path
names=['n1','n1_pzero','n1_rzero','n1_rpzero'];out=[]
for name in names:
 rec=json.loads(Path('work/316_'+name+'_full.json').read_text());rec['name']=name
 if name!='n1':rec['patches']=json.loads(Path('work/316_'+name+'_patches.json').read_text())
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_nets_reduced_square_flag_excluded_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
