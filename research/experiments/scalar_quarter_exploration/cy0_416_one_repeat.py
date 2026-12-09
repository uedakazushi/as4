import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};sub={z[j]:0 for j,w in enumerate(D['weights'])if tuple(w)!=(1,1,1,1)and j!=0}
p=s.sympify(D['pf'],locals=ns).subs(sub);print('PF',s.factor(p),flush=True)
for jk,e in D['E'].items():
 e=s.factor(s.sympify(e,locals=ns).subs(sub));
 if e:print(jk,e,flush=True)
