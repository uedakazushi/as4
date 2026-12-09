import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};u,v=s.symbols('u v');su={zz:0 for zz in z};su.update({z[0]:1,z[17]:1,z[4]:-v,z[8]:v,z[11]:u,z[5]:u/4,z[10]:u/4,z[14]:v});C=s.Matrix([[s.sympify(e,locals=ns).subs(su)for e in row]for row in D['C']]);Th=(s.I*C[6:,:6]*C[:6,:6].inv()).applyfunc(s.factor);print('P',s.factor(s.sympify(D['pf'],locals=ns).subs(su)),flush=True)
for j in range(6):print(j,list(Th[:,j]),flush=True)
Path('work/427_opposite_family.json').write_text(json.dumps({'theta':[[str(e)for e in row]for row in Th.tolist()],'C':[[str(e)for e in row]for row in C.tolist()]},indent=2)+'\n')
