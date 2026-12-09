import json,sympy as s
from pathlib import Path
names=['N3_square_bc','N3_bc_s0_00','N3_bc_s0_01','N3_bc_s0_10','N3_bc_s0_11'];out=[]
def witness(name):return [[int(j)-1,int(k)-1,v]for j,k,v in(line.split('|')for line in Path('work/'+name).read_text().splitlines())]
for name in names:
 rec=json.loads(Path('work/327_'+name+'_full.json').read_text());rec['name']=name
 if name=='N3_square_bc':
  for field in ['N','C']:rec[field]=[[str(s.sympify(v).subs(s.Symbol('s0'),1).expand())for v in row]for row in rec[field]]
  for field in ['U','H']:rec[field]=[str(s.sympify(v).subs(s.Symbol('s0'),1).expand())for v in rec[field]]
  for field in ['kernel_determinant','constraint_determinant']:rec[field]=str(s.sympify(rec[field]).subs(s.Symbol('s0'),1))
 rec['pf']=json.loads(Path('work/327_'+name+'_pf.json').read_text())
 if name in ['N3_bc_s0_01','N3_bc_s0_11']:rec['witness']=witness('327_'+name+'_witness.txt')
 if name=='N3_square_bc':rec['witness']=witness('327_bc_structural_witness.txt');rec['conditional_witness']=witness('327_bc_conditional_witness.txt')
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_third_net_mixed_square_flag_excluded_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
