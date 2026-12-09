import json
from pathlib import Path
rec=json.loads(Path('work/311_y1_v1_pf_pf.json').read_text());W=[['0']*2 for _ in rec['pfaffians']]
for line in Path('work/311_y1_v1_pf_witness.txt').read_text().splitlines():
 a,b,q=line.split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
rec['witness']=W;p={'open':rec,'boundary':[json.loads(Path('work/311_'+name+'.json').read_text())|{'name':name}for name in['y1_delta0','y1_t0w0','y1_t0w1']]};Path('research_inputs/scalar_quarter_three_reduced_points_coordinate_flag_excluded_witness.json').write_text(json.dumps(p,indent=2)+'\n')
