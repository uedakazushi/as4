import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};sub={zz:0 for zz in z};sub.update({z[0]:1,z[17]:1});sub.update({z[k]:z[k]for k in[4,5,8,10,11,14]})
for jk,e in D['E'].items():
 e=s.factor(s.sympify(e,locals=ns).subs(sub));
 if e:print(jk,e)
