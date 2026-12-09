import json,sympy as s
from pathlib import Path
slug='scalar_quarter_six_additive_locus_complete'
p=json.load(open('work/293_additive_chart.json'));p.pop('C');p.pop('B11')
p['annihilators']=json.load(open('work/293_additive_ann_polynomial_witness.json'))
p['restrictions']=json.load(open('work/293_restricted_polynomial_witness.json'))
W=[['0']*13 for _ in range(165)]
for line in open('work/293_special_witness.txt'):
 a,b,c=line.rstrip().split('|');W[int(a)-1][int(b)-1]=str(s.sympify(c.replace('^','**')))
p['quadratic_boundary']={'minimal_polynomial':'aa**2-aa+1','powers':[2,2,2,1,2,1,1,2,2,1,2,2,2],'witness':W}
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(p,indent=2)+'\n')
