import json,re
from pathlib import Path
p=json.load(open('work/299_line_k3.json'));rec=p[1];W=[['0']*6 for _ in range(110)]
for line in open('work/299_secant_witness.txt'):
 a,b,q=line.rstrip().split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
rec['witness']=W;rec['powers']=[int(k)for h,k in re.findall(r'^POWER (\d+)\|(\d+)$',Path('work/299_secant_lift.log').read_text(),re.M)]
Path('research_inputs/scalar_quarter_line_full_binary_excluded_witness.json').write_text(json.dumps(p,indent=2)+'\n')
