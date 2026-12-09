import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};C=s.Matrix([[s.sympify(e,locals=ns)for e in row]for row in D['C']]);sub={z[j]:0 for j,w in enumerate(D['weights'])if tuple(w)!=(1,1,1,1)and j!=0};sub[z[0]]=1
for sign in[1,-1]:
 ii=sign*s.I;su=sub|{z[11]:-2*ii*z[14],z[5]:((ii-1)*z[8]+(2*ii-2)*z[10]-4*ii*z[14])/4,z[4]:((1-ii)*z[8]+(2*ii-2)*z[10]-4*z[14])/2};cc=C.subs(su,simultaneous=True);Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.factor);print('SIGN',sign,flush=True)
 for j in range(6):print(j,list(Th[:,j]),flush=True)
