import json
from pathlib import Path
specs=json.loads(Path('work/336_lift_specs.json').read_text());out=[]
for tail in ['w1_11','w1_10','w1_01','w1_00','y1_100','y1_101','y1_010','y1_011','u1_01','u1_11','zero_011','zero_001','zero_101']:
 name='N3_sf_bd_'+tail;rec=json.loads(Path('work/336_'+name+'_full.json').read_text());rec['name']=name
 if tail in specs:
  rec['pf']=json.loads(Path('work/336_'+name+'_pf.json').read_text());rec['spec']=specs[tail];rec['witness']=[[int(j)-1,int(k)-1,v]for j,k,v in(line.split('|')for line in Path('work/336_bd_'+tail+'_witness.txt').read_text().splitlines())]
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_third_net_transverse_bd_flag_excluded_witness.json.gz').write_bytes(__import__('gzip').compress((json.dumps({'families':out},indent=2)+'\n').encode(),compresslevel=9,mtime=0))
