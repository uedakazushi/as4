import json
from pathlib import Path
out=[]
for bits in ['000','001','010','011','100','101','110','111']:
 name='N3_b_'+bits;rec=json.loads(Path('work/327_'+name+'_full.json').read_text());rec['name']=name
 if bits in ['000','010','100','110']:
  rec['pf']=json.loads(Path('work/327_'+name+'_pf.json').read_text());rec['witness']=[[int(j)-1,int(k)-1,v]for j,k,v in(line.split('|')for line in Path('work/332_b_'+bits+'_witness.txt').read_text().splitlines())]
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_third_net_ab_square_flag_excluded_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
