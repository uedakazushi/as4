import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
p,q,r,v0=s.symbols('p q r v0');u1,u2,u3=s.symbols('u1 u2 u3');rec=json.load(open('work/310_pf.json'));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(z))for z in rec['U']],*K);D=s.diag(*([1]*5+[s.I]*6));F0=(Z*D*s.Matrix(rec['Cr'])*D).applyfunc(s.expand)
for name,sub,vs in [('A',{u1:0,q:0,p:-r},[r,v0,u2,u3]),('B',{u3:0,q:0,p:0},[r,v0,u1,u2]),('C',{u2:0,q:r,p:0},[r,v0,u1,u3])]:
 F=F0.subs(sub,simultaneous=True).applyfunc(s.expand);dom=s.QQ_I.frac_field(*vs);T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));rank=len(DomainMatrix.from_Matrix(T).convert_to(dom).rref()[1]);print(name,'A3',64-rank,flush=True);R=DomainMatrix.from_Matrix(F.T).convert_to(dom).rref()[0].to_Matrix()[:6,:];print('R',R,flush=True)
