import json,sympy as s
from pathlib import Path
j=json.load(open('work/292_diagonal_generic_witness.json'));ss=json.load(open('work/292_ss_chart.json'));ds=json.load(open('work/292_diagonal_data.json'));x,y=s.symbols('x y')
j['pf_indices']=ss['pf_indices'];j['pf_divisors']=[str(s.expand(s.sympify(a).subs(x,1)*s.sympify(b)))for a,b in zip(ss['pf_contents'],ds['pf_additional_contents'])];j['H_divisors']=[str(s.expand(s.sympify(a).subs(x,1)*s.sympify(b)))for a,b in zip(ss['H_contents'],ds['H_additional_contents'])]
for name,n in [('two',5),('fourthirds',2)]:
 W=[['0']*n for _ in j['pf_indices']]
 for line in open('work/292_diagonal_'+name+'_witness.txt'):
  a,b,c=line.rstrip().split('|');W[int(a)-1][int(b)-1]=c.replace('^','**')
 j['boundary_'+name]={'witness':W}
j['boundary_two']['linear_generators']=['z3-z9','z2+z5+z7','z1-z5+2*z9','z0-z7-2*z9'];j['boundary_two']['linear_powers']=[2,1,2,2]
Path('research_inputs/scalar_quarter_six_matching_diagonals_excluded_witness.json').write_text(json.dumps(j,indent=2)+'\n')
