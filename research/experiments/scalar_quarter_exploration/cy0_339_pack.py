import json,gzip
from pathlib import Path
names=['w1y1', 'w1y1_x0', 'w1y1_J0', 'w1y0t1', 'w1y0t1_x0', 'w1y0t1_x1', 'w1y0t0', 'w1y0t0_x1', 'w0y1v1', 'w0y1v0', 'w0y0v1x0', 'w0y0v1x1', 'w0y0v0t0', 'w0y0v0t1'];out=[]
for tail in names:
 name='N3_sf_bcdiff_'+tail;rec=json.loads(Path('work/339_'+name+'_full.json').read_text());rec['name']=name
 if any(v!='0'for v in rec['H']):
  rec['pf']=json.loads(Path('work/339_'+name+'_pf.json').read_text());rec['witness']=[[int(j)-1,int(k)-1,v]for j,k,v in(line.split('|')for line in Path('work/339_bcdiff_'+tail+'_witness.txt').read_text().splitlines())]
 out.append(rec)
p=Path('research_inputs/scalar_quarter_two_point_third_net_mixed_bcdiff_flag_excluded_witness.json.gz');p.write_bytes(gzip.compress((json.dumps({'families':out},indent=2)+'\n').encode(),mtime=0));print('input bytes',p.stat().st_size)
