import json
from pathlib import Path
names=['N3_square_c','N3_square_c_u0','N3_c_001','N3_c_010','N3_c_011','N3_c_101'];out=[]
def witness(name):return [[int(j)-1,int(k)-1,v]for j,k,v in(line.split('|')for line in Path('work/'+name+'_witness.txt').read_text().splitlines())]
for name in names:
 rec=json.loads(Path('work/327_'+name+'_full.json').read_text());rec['name']=name
 if name.startswith('N3_c_'):
  rec['pf']=json.loads(Path('work/327_'+name+'_pf.json').read_text())
  if name!='N3_c_101':rec['witness']=witness('330_'+name)
  if name=='N3_c_011':rec['charts']={chart:witness('330_c011_'+chart)for chart in['mid','zero','half']}
  if name=='N3_c_101':rec['charts']={chart:witness('330_c101_'+chart)for chart in['global','open','closed','zero','half']}
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_third_net_ac_square_flag_complete_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
