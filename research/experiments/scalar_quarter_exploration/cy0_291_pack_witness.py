import json
from pathlib import Path
src=json.load(open('research_inputs/scalar_quarter_edge_nonzero_line_chart_witness.json'));n=len(src['pf_indices'])+1;W=[['0','0']for _ in range(n)];powers=[]
for line in open('work/291_cross_linear_powers.txt'):
 a,b=line.rstrip().split('|');assert int(a)==len(powers)+1;powers.append(int(b))
for line in open('work/291_cross_linear_witness.txt'):
 a,b,c=line.rstrip().split('|');W[int(a)-1][int(b)-1]=c.replace('^','**')
Path('research_inputs/scalar_quarter_edge_complete_witness.json').write_text(json.dumps({'variables':src['variables'],'pf_indices':src['pf_indices'],'generators':['u2-2*u11','u4-2*u10'],'powers':powers,'witness':W,'source_ideal':'primitive Pf8 plus primitive H_ab; multiplier cubic is primitive H_ac'},indent=2)+'\n')
