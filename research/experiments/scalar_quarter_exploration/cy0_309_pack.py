import json,re
from pathlib import Path
p={'constant_cases':json.load(open('work/309_l_bc_constant.json')),'generic':json.load(open('work/309_generic_pf.json'))}
for ix,n in[(0,16),(1,15),(4,13),(5,6)]:
 rec=p['constant_cases'][ix];W=[['0']*n for _ in rec['pfaffians']]
 for line in open('work/309_'+rec['name']+'_witness.txt'):
  a,b,q=line.rstrip().split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
 rec['witness']=W;log=Path('work/309_'+rec['name']+'_lift.log').read_text();rec['powers']=[list(map(int,m))for m in re.findall(r'^POWER (\d+)\|(\d+)\|(\d+)$',log,re.M)]
Path('research_inputs/scalar_quarter_three_point_two_coordinate_flag_complete_witness.json').write_text(json.dumps(p,indent=2)+'\n')
