import json
from pathlib import Path
slug='scalar_quarter_smooth_conic_complete';p=json.load(open('work/296_conic_pf.json'))[0];norm=json.load(open('work/296_normalized_beta.json'))
for rec,fn in zip(norm,['work/296_nonisotropic_all_witness.txt','work/296_isotropic_witness.txt']):
 W=[['0']*16 for _ in range(150)]
 for line in open(fn):
  a,b,q=line.rstrip().split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
 rec['witness']=W
p['normalized_charts']=norm;Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(p,indent=2)+'\n')
