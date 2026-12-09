from pathlib import Path
import json,gzip
out={'families':[],'zero_families':[],'minus_boundaries':[]}
for name,count in [('ann3_normalized',6),('pencil',3),('zero_linear',3)]:
 rec=json.loads(Path('work/314_'+name+'_pf.json').read_text());rec['name']=name;rec['target_count']=count;W=[]
 for line in Path('work/314_'+name+'_witness.txt').read_text().splitlines():
  i,j,v=line.split('|')
  if v!='0':W.append([int(i)-1,int(j)-1,v])
 rec['witness']=W;out['families'].append(rec)
for name in ['pencil_y0','zero_q0']:out['zero_families'].append(json.loads(Path('work/314_'+name+'_patches.json').read_text())|{'name':name})
for name in ['pencil_y-1','zero_q-1']:out['minus_boundaries'].append(json.loads(Path('work/314_'+name+'.json').read_text())|{'name':name})
raw=json.dumps(out,indent=2).encode();p=Path('research_inputs/scalar_quarter_three_point_full_transverse_flag_excluded_witness.json.gz');p.write_bytes(gzip.compress(raw,mtime=0));print('PACKED',len(raw),p.stat().st_size)
