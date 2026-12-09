import json,sympy as s
from pathlib import Path
out=[]
for name in ['N2_trans_balanced','N2_balanced_K0','N2_balanced_D0','N2_balanced_w0v1','N2_balanced_wv0y1','N2_balanced_wv0y1xquarter','N2_balanced_wvy0']:
 rec=json.loads(Path('work/325_'+name+('_rebased'if name=='N2_balanced_wvy0'else'_full')+'.json').read_text());rec['name']=name;rec['patches']=[]
 for suffix in ['extra_patches','final_patches']:
  p=Path('work/325_'+name+'_'+suffix+'.json')
  if p.exists():rec['patches']+=json.loads(p.read_text())
 if name=='N2_balanced_wvy0':
  old=json.loads(Path('work/325_'+name+'_full.json').read_text());rec['patches']=[{k:old[k]for k in ['constraint_rows','constraint_cols','constraint_determinant']}]
 for field in ['N','C']:rec[field]=[[str(s.cancel(v).expand())for v in row]for row in rec[field]]
 out.append(rec)
t=s.symbols('t');bez=[]
for f,g in [((12*t+1)**3,(t*(4*t-1))**3),(t**3,(t+1)**4)]:
 aa,bb,h=s.gcdex(f,g,t);assert h==1;bez.append({'f':str(f),'g':str(g),'a':str(aa),'b':str(bb)});print('BEZOUT',aa,bb)
Path('research_inputs/scalar_quarter_two_point_second_net_balanced_flag_excluded_witness.json').write_text(json.dumps({'families':out,'bezout':bez},indent=2)+'\n')
