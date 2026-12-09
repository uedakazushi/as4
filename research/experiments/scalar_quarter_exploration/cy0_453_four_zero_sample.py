import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};C=s.Matrix([[s.sympify(v,locals=ns)for v in row]for row in D['C']]);pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
for case,rep in[(0,[0,1,2,3])]:
 sub={zz:0 for zz in z};sub.update({z[j]:1 for j in rep});sub[z[3]]=2;ii=s.I
 if case==0:sub.update({z[10]:1,z[14]:2,z[11]:-4*ii,z[8]:-2*ii,z[5]:-ii,z[4]:-6})
 else:sub.update({z[8]:1,z[10]:1,z[14]:2,z[11]:-4*ii,z[4]:((1-ii)+(2*ii-2)-8)/2,z[5]:((ii-1)+(2*ii-2)-8*ii)/4})
 cc=C.subs(sub);Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.simplify);print('CASE',case,'THETA',Th,flush=True);R=s.zeros(16,6)
 for j,(a,b)in enumerate(pairs):
  R[4*a+b,j]+=s.Rational(1,2);R[4*b+a,j]+=s.Rational(1,2)
  for k,(c,d)in enumerate(pairs):R[4*c+d,j]+=Th[k,j];R[4*d+c,j]-=Th[k,j]
 M=s.Matrix.hstack(*[s.kronecker_product(R,s.eye(4)[:,j])for j in range(4)],*[s.kronecker_product(s.eye(4)[:,j],R)for j in range(4)]);print('H3',64-DomainMatrix.from_Matrix(M).to_field().rank(),flush=True)
