import json,re
from pathlib import Path
p=json.load(open('work/302_line_k3.json'))[:4]
for ix,nn in [(1,24),(3,12)]:
 rec=p[ix];name=rec['name'];W=[['0']*nn for _ in rec['pfaffians']]
 for line in open('work/302_'+name+'_witness.txt'):
  a,b,q=line.rstrip().split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
 rec['witness']=W;log=Path('work/302_'+name+'_lift.log').read_text();rec['powers']=[list(map(int,m))for m in re.findall(r'^POWER (\d+)\|(\d+)\|(\d+)$',log,re.M)];rec['zero_powers']=[list(map(int,m))for m in re.findall(r'^ZERO_POWER (\d+)\|(\d+)$',log,re.M)]
Path('research_inputs/scalar_quarter_line_ranktwo_binary_complete_witness.json').write_text(json.dumps(p,indent=2)+'\n')
