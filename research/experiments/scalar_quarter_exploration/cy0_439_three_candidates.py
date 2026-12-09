import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};C=s.Matrix([[s.sympify(v,locals=ns)for v in row]for row in D['C']]);sub={zz:0 for zz in z};u=2*s.sqrt(2);sub.update({z[0]:1,z[3]:1,z[9]:1,z[11]:u,z[5]:u/4,z[10]:u/4});cc=C.subs(sub);Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.simplify)
print('THETA',Th,flush=True)
pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];R=s.zeros(16,6)
for j,(a,b)in enumerate(pairs):
 R[4*a+b,j]+=s.Rational(1,2);R[4*b+a,j]+=s.Rational(1,2)
 for k,(c,d)in enumerate(pairs):R[4*c+d,j]+=Th[k,j];R[4*d+c,j]-=Th[k,j]
# Work in Q(i,sqrt2); DomainMatrix exact rank.
M=s.Matrix.hstack(*[s.kronecker_product(R,s.eye(4)[:,j])for j in range(4)],*[s.kronecker_product(s.eye(4)[:,j],R)for j in range(4)])
print('H3',64-DomainMatrix.from_Matrix(M).to_field().rank(),flush=True)
Path('work/439_three_candidate.json').write_text(json.dumps({'theta':[[str(v)for v in row]for row in Th.tolist()]},indent=2)+'\n')
