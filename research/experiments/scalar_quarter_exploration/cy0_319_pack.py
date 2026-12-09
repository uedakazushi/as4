import json
from pathlib import Path
families=[]
for name,suffix in [('trans_b_reduced_x1','minimal0'),('trans_b_reduced_x0','minimal0'),('trans_b_y1v1','pf'),('trans_b_y1v0','minimal0'),('trans_b_u1v1','pf'),('trans_b_u1v0','full'),('trans_b_zero_x1t1','full')]:
 rec=json.loads(Path('work/319_'+name+'_'+suffix+'.json').read_text());rec['name']=name
 if suffix=='pf':rec['witness']=[[int(j)-1,int(k)-1,q]for j,k,q in[l.split('|',2)for l in Path('work/319_'+name+'_witness.txt').read_text().splitlines()]]
 families.append(rec)
constants=json.loads(Path('work/319_constant.json').read_text())+json.loads(Path('work/319_extra.json').read_text())
for rec in constants:
 if rec['name']in['trans_b_zero_100','trans_b_zero_101']:rec['witness']=[[int(j)-1,int(k)-1,q]for j,k,q in[l.split('|',2)for l in Path('work/319_'+rec['name']+'_witness.txt').read_text().splitlines()]]
Path('research_inputs/scalar_quarter_two_point_first_net_transverse_coordinate_flag_excluded_witness.json').write_text(json.dumps({'families':families,'constants':constants},indent=2)+'\n')
