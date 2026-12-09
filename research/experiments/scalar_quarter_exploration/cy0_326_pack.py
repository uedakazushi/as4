import json,sympy as s
from pathlib import Path
names=['N2_last_y1v1','N2_last_y1v0','N2_last_y0w1','N2_last_yw0x1','N2_last_ywx0v1','N2_last_y1v1_q1','N2_last_y1v0_q1','N2_last_y0w1_q1','N2_last_yw0x1_q1','N2_last_ywx0v1_q1','N2_last_y0w1_x0','N2_q0_y1v1','N2_q0_y1v0t1','N2_q0_y0w1t1','N2_q0_y0w1t1x0','N2_q0_y0w1t1x1','N2_q0_y0w1t0','N2_q0_yw0u1x1','N2_q0_yw0u1x0v1','N2_q0_slopes0x1t0','N2_q0_slopes0x1t1','N2_q0_slopes0x0v1','N2_q0_slopes0xv0t1']
ids={'N2_q0_y0w1t1':[1,2,3,4,5],'N2_q0_y0w1t1x1':[1,2,3,4,5],'N2_q0_y0w1t0':[4],'N2_q0_yw0u1x1':[2,4,5],'N2_q0_slopes0x0v1':list(range(6))};out=[]
for name in names:
 rec=json.loads(Path('work/326_'+name+'_full.json').read_text());rec['name']=name
 if name in ids:
  rec['pf']=json.loads(Path('work/326_'+name+'_pf.json').read_text());rec['target_indices']=ids[name];rec['witness']=[[int(j)-1,int(k)-1,v]for j,k,v in(line.strip().split('|')for line in Path('work/326_'+name+'_witness.txt').read_text().splitlines())]
 for field in ['N','C']:
  rec[field]=[[str(s.cancel(v).expand())for v in row]for row in rec[field]]
  assert all(not s.denom(s.sympify(v)).free_symbols for row in rec[field]for v in row)
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_second_net_complete_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
