import json,gzip
from pathlib import Path
names=['u1w1', 'u1w1_A0', 'u1w1_K0_patch', 'u0w1_t1', 'u0w1_t1_vx', 'u0w1_t0', 'u0w1_t0_x0', 'u0w1_t0_vx', 'u1w0_t1', 'u1w0_t1_vx', 'u1w0_t0v1', 'u1w0_t0v1_x1', 'u1w0_t0v0', 'u0w0_t1v1', 'u0w0_t1v1_x1', 'u0w0_t1v0x0', 'u0w0_t1v0x1', 'u0w0_t0', 'u0w0_t0_patch'];out=[]
for tail in names:
 name='N3_sf_bcd_'+tail;rec=json.loads(Path('work/338_'+name+'_full.json').read_text());rec['name']=name
 if any(v!='0'for v in rec['H']):
  rec['pf']=json.loads(Path('work/338_'+name+'_pf.json').read_text());rec['witness']=[[int(j)-1,int(k)-1,v]for j,k,v in(line.split('|')for line in Path('work/338_bcd_'+tail+'_witness.txt').read_text().splitlines())]
 out.append(rec)
p=Path('research_inputs/scalar_quarter_two_point_third_net_mixed_bcd_flag_excluded_witness.json.gz');p.write_bytes(gzip.compress((json.dumps({'families':out},indent=2)+'\n').encode(),mtime=0));print('input bytes',p.stat().st_size)
