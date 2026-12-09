import json,sympy as S
from pathlib import Path
t,z=S.symbols('t z');D=json.load(open('work/3622_pencil_absolute_rank_h2y0.json'));p=S.sympify(D['polynomial']);d=S.factor(S.discriminant(p,z));print('DISCRIMINANT',d,flush=True);fac=S.factor_list(d,t);print('FACTORS',fac,flush=True);Path('work/3623_pencil_discriminant.json').write_text(json.dumps({'polynomial':str(p),'discriminant':str(d),'factors':[(str(a),int(e))for a,e in fac[1]]},indent=2)+'\n')
