import json,re
from pathlib import Path
slug='scalar_quarter_reducible_conic_complete';p=json.load(open('work/296_conic_pf.json'))[1];norm=json.load(open('work/297_normalized_beta.json'))
for rec,stem,n in zip(norm,['transverse_all','mixed','axis'],[16,15,8]):
 W=[['0']*n for _ in range(142)]
 for line in open('work/297_'+stem+'_witness.txt'):
  a,b,q=line.rstrip().split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
 rec['witness']=W
 log=Path('work/297_'+stem+'_lift.log').read_text();rec['membership_powers']=[list(map(int,m))for m in re.findall(r'^POWER (\d+)\|(\d+)\|(\d+)$',log,re.M)];rec['zero_powers']=[list(map(int,m))for m in re.findall(r'^ZERO_POWER (\d+)\|(\d+)$',log,re.M)]
p['normalized_charts']=norm;Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(p,indent=2)+'\n')
