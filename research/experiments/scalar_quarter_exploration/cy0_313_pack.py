import json
from pathlib import Path
out={'families':[],'boundaries':[]}
for name,n in [('delta_nonzero',6),('delta0_k1',3),('delta0_k0',3),('wy0_t0',3),('wy0_t1',3)]:
 rec=json.loads(Path('work/313_'+name+'_pf.json').read_text());rec['name']=name;W=[]
 for line in Path('work/313_'+name+'_witness.txt').read_text().splitlines():
  i,j,q=line.split('|')
  if q!='0':W.append([int(i)-1,int(j)-1,q])
 rec['witness']=W;rec['target_count']=n;out['families'].append(rec)
for name in [p+str(h)for h in[0,1,-1]for p in['k1_w','k0_w','t0_x','t1_x']]+['k1_w0_t0']:
 rec=json.loads(Path('work/313_'+name+'.json').read_text());rec['name']=name;out['boundaries'].append(rec)
p=Path('research_inputs/scalar_quarter_three_point_two_coordinate_transverse_flag_excluded_witness.json');p.write_text(json.dumps(out,indent=2)+'\n');print('PACKED',p.stat().st_size)
