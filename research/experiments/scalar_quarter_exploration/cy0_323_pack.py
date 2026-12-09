import json,sympy as s
from pathlib import Path
names=['general','u0','su0','q0','q0s0','q0u0','q0su0','qminus1','qm1s0','qm1u0','qm1su0','q1','q1u0','q1su0','bcd','bcdu0','bcdsu0','bcdstu0','d','dq0','dsum0','dqs0']
out=[]
for name in names:
 rec=json.loads(Path('work/323_N2_square_'+name+('_rebased'if name=='dqs0'else'_full')+'.json').read_text());rec['name']=name
 if name in ['su0','q0s0','qm1s0','qm1su0','d']:rec['patches']=json.loads(Path('work/323_N2_square_'+name+'_extra_patches.json').read_text())
 if name=='q0u0':
  pf=json.loads(Path('work/323_N2_square_q0u0_pf.json').read_text());rec['pf']=pf;rec['witness']=[[int(j)-1,int(k)-1,v]for j,k,v in(line.strip().split('|')for line in Path('work/323_q0u0_witness.txt').read_text().splitlines())]
  for field in ['U']:rec[field]=[str(s.sympify(v).subs(s.Symbol('s0'),1))for v in rec[field]]
 for field in ['N','C']:
  rec[field]=[[str(s.cancel(s.sympify(v).subs(s.Symbol('s0'),1)if name=='q0u0'else s.sympify(v)).expand())for v in row]for row in rec[field]]
  assert all(not s.denom(s.sympify(v)).free_symbols for row in rec[field]for v in row)
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_second_net_square_flags_excluded_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
