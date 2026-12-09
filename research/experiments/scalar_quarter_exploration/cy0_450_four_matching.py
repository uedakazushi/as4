import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};C=s.Matrix([[s.sympify(v,locals=ns)for v in row]for row in D['C']]);u=s.symbols('u');l=u*u/8-1;su={zz:0 for zz in z};su.update({z[0]:1,z[3]:1,z[9]:1,z[17]:l,z[11]:u,z[5]:u/4,z[10]:u/4});cc=C.subs(su);Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.factor);print('THETA',Th,flush=True);pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];R=s.zeros(16,6)
for j,(a,b)in enumerate(pairs):
 R[4*a+b,j]+=s.Rational(1,2);R[4*b+a,j]+=s.Rational(1,2)
 for k,(c,d)in enumerate(pairs):R[4*c+d,j]+=Th[k,j];R[4*d+c,j]-=Th[k,j]
left=[(0,1),(0,2),(3,1),(3,2)];right=[(1,0),(2,0),(1,3),(2,3)];cols=[0,1,4,5];L=R[[4*a+b for a,b in left],cols].T;RR=R[[4*a+b for a,b in right],cols].T;det=s.factor(L.det());rules=(-L.inv()*RR).applyfunc(s.factor);print('LEFT_DET',det,flush=True);print('RULES',rules,flush=True);Path('work/450_four_matching.json').write_text(json.dumps({'theta':[[str(v)for v in row]for row in Th.tolist()],'rules':[[str(v)for v in row]for row in rules.tolist()],'left_determinant':str(det)},indent=2)+'\n')
