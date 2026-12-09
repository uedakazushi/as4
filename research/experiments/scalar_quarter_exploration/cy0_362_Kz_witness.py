import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
r=json.load(open('work/361_D1_sq_Kz_pf.json'));z=s.symbols('xi:7');u0,u1,u2,u3,u4,u5,u6=z
P=[s.Poly(s.sympify(e),*z)for e in r['pfaffians']]
T=[u6**3*(u3-u4),u6**2*(u3*u5-u4*u5+2*u4*u6),u6**2*(u0*u6+u1*u5-u2*u4-u4*u4),2*u0*u1*u6*u6+2*u1*u1*u5*u6-2*u1*u2*u4*u6-2*u1*u4*u4*u6+u3**4-u4**4,3*u0*u1*u6*u6+3*u1*u1*u5*u6-3*u1*u2*u4*u6-3*u1*u4*u4*u6+2*u3**3*u4-2*u4**4]
mons=sorted(set().union(*(set(p.monoms())for p in P)));A=s.Matrix([[p.coeff_monomial(m)for p in P]for m in mons]);cols=DomainMatrix.from_Matrix(A).convert_to(s.QQ).rref()[1];B=A[:,list(cols)];rows=DomainMatrix.from_Matrix(B.T).convert_to(s.QQ).rref()[1];Bi=B[list(rows),:].inv();witness=[]
for j,tar in enumerate(T):
 tar=s.Poly(tar,*z);rhs=s.Matrix([tar.coeff_monomial(m)for m in mons]);co=Bi*rhs[list(rows),:];assert B*co==rhs and set(tar.monoms())<=set(mons)
 for k,c in zip(cols,co):
  if c:witness.append([k,j,str(c)])
print('FIVE_QUARTIC_IDENTITIES_PASS','terms',len(witness))
Path('work/362_Kz_membership.json').write_text(json.dumps({'targets':list(map(str,T)),'witness':witness},indent=2)+'\n')
