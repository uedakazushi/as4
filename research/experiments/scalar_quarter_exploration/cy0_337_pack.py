import json
from pathlib import Path
names=['uw1_diff','uw1_J0_patch','uw1_equal','uw1_zero','u0w1_11_x','u0w1_10_0','u0w1_10_1','u0w1_01_patch','u0w1_00_1','u1w0_11_x','u1w0_10_0','u1w0_10_1','u1w0_01_patch','u1w0_00_1','uw0_010','uw0_011','uw0_100','uw0_101','uw0_110','uw0_111'];out=[]
for tail in names:
 name='N3_sf_bc_'+tail;rec=json.loads(Path('work/337_'+name+'_full.json').read_text());rec['name']=name
 if any(v!='0'for v in rec['H']):
  rec['pf']=json.loads(Path('work/337_'+name+'_pf.json').read_text());rec['witness']=[[int(j)-1,int(k)-1,v]for j,k,v in(line.split('|')for line in Path('work/337_bc_'+tail+'_witness.txt').read_text().splitlines())]
 out.append(rec)
p=Path('research_inputs/scalar_quarter_two_point_third_net_transverse_bc_flag_excluded_witness.json');p.write_text(json.dumps({'families':out},indent=2)+'\n');print('input bytes',p.stat().st_size)
