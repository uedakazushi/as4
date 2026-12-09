import json,re
from pathlib import Path
p=json.load(open('work/300_line_k3.json'))
for rec,n in zip(p,[6,8,7]):
 W=[['0']*n for _ in rec['pfaffians']]
 for line in open('work/300_'+rec['name']+'_witness.txt'):
  a,b,q=line.rstrip().split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
 rec['witness']=W
Path('research_inputs/scalar_quarter_line_nondegenerate_pencil_excluded_witness.json').write_text(json.dumps(p,indent=2)+'\n')
