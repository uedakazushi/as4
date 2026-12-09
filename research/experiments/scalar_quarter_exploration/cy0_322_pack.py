import json,sympy as s
from pathlib import Path
spec=[('generic','322_generic_full.json',[]),('K0','321_rnonzero_K0_shifted_full.json',['321_rnonzero_K0_shifted_patches.json']),('D0','322_rnonzero_D0_shifted_full.json',['322_rnonzero_D0_shifted_extra_patches.json','322_rnonzero_D0_shifted_final_patches.json']),('w0A1','321_rnonzero_w0A1_full.json',['321_rnonzero_w0A1_patches.json','321_rnonzero_w0A1_extra_patches.json']),('wA0y1','321_rnonzero_wA0y1_full.json',['321_rnonzero_wA0y1_extra_patches.json']),('wAy0','321_rnonzero_wAy0_full.json',['321_rnonzero_wAy0_patches.json']),('D0r1','322_D0_r1_full.json',['322_D0_r1_last_patches.json']),('D0r1y1','322_D0_r1_y1_full.json',['322_D0_r1_y1_cover_patches.json']),('w0A1r1','322_w0A1_r1_full.json',['322_w0A1_r1_last_patches.json']),('w0A1r1q0','322_w0A1_r1_q0_full.json',['322_w0A1_r1_q0_cover_patches.json'])]
out=[]
for name,file,patchfiles in spec:
 rec=json.loads(Path('work/'+file).read_text());rec['name']=name;rec['patches']=[]
 for file in patchfiles:rec['patches']+=json.loads(Path('work/'+file).read_text())
 for field in ['N','C']:
  rec[field]=[[str(s.cancel(v).expand())for v in row]for row in rec[field]]
  assert all(not s.denom(s.sympify(v)).free_symbols for row in rec[field]for v in row)
 out.append(rec)
Path('research_inputs/scalar_quarter_two_point_first_net_complete_witness.json').write_text(json.dumps({'families':out},indent=2)+'\n')
