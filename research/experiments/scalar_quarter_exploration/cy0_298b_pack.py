import json,re
from pathlib import Path
p=json.load(open('work/296_conic_pf.json'))[2];norm=json.load(open('work/298b_normalized_beta.json'))
for rec in norm:
 W=[['0']*6 for _ in range(142)]
 for line in open('work/298b_'+rec['case']+'_witness.txt'):
  a,b,q=line.rstrip().split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
 rec['witness']=W;rec['H_exponents']=[int(k)for h,k in re.findall(r'^POWER (\d+)\|(\d+)$',Path('work/298b_'+rec['case']+'_lift.log').read_text(),re.M)]
p['normalized_charts']=norm;Path('research_inputs/scalar_quarter_double_conic_excluded_witness.json').write_text(json.dumps(p,indent=2)+'\n')
