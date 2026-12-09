import json
from pathlib import Path
out=[]
for tail in ['w1x1','w1_100','w1_101','v1','v0t1_u0','v0t1_u1']:
 name='N3_sf_cd_'+tail;rec=json.loads(Path('work/335_'+name+'_full.json').read_text());rec['name']=name
 if tail not in ['w1_100','w1_101']:
  rec['pf']=json.loads(Path('work/335_'+name+'_pf.json').read_text());rec['witness']=[[int(j)-1,int(k)-1,v]for j,k,v in(line.split('|')for line in Path('work/335_cd_'+tail+'_witness.txt').read_text().splitlines())]
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_third_net_transverse_coordinate_flag_complete_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
