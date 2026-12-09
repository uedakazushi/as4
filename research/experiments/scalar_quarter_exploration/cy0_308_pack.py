import json
from pathlib import Path
p={'constant_cases':json.load(open('work/308_l_b_constant.json')),'generic':json.load(open('work/308_l_b_nonzero_generic_unit.json'))}
for rec,n in zip(p['constant_cases'],[12,14,6,6]):
 W=[['0']*n for _ in rec['pfaffians']]
 for line in open('work/308_'+rec['name']+'_witness.txt'):
  a,b,q=line.rstrip().split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
 rec['witness']=W
Path('research_inputs/scalar_quarter_three_point_coordinate_flag_excluded_witness.json').write_text(json.dumps(p,indent=2)+'\n')
