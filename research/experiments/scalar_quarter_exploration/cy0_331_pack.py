import json
from pathlib import Path
names=['N3_square_cd','N3_cd_1_0_-1','N3_cd_0_0_1','N3_cd_0_1_0'];out=[]
for name in names:
 rec=json.loads(Path('work/327_'+name+'_full.json').read_text());rec['name']=name
 if name in['N3_cd_0_0_1','N3_cd_0_1_0']:
  rec['pf']=json.loads(Path('work/327_'+name+'_pf.json').read_text());rec['witness']=[[int(j)-1,int(k)-1,v]for j,k,v in(line.split('|')for line in Path('work/331_'+name+'_witness.txt').read_text().splitlines())]
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_third_net_mixed_cd_square_flag_excluded_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
