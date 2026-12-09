import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
p=json.load(open('work/309_l_bc_constant.json'));u=s.symbols('u:7')
for name,ix,sub in [('zero0A',0,dict.fromkeys(u,0)|{u[1]:1,u[4]:-1,u[5]:1}),('p0A',4,dict.fromkeys(u,0)|{u[0]:-1,u[2]:1,u[4]:-1,u[6]:1})]:
 rec=p[ix];C=s.Matrix(rec['C']).subs(sub,simultaneous=True);D=s.diag(*([1]*5+[s.I]*6));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']],*K);F=(Z*D*C*D).applyfunc(s.expand);cols=F.rref()[1];R=F[:,cols];assert len(cols)==6
 for n in[3,4,5]:
  T=s.Matrix.hstack(*[s.kronecker_product(s.eye(4**j),R,s.eye(4**(n-2-j)))for j in range(n-1)]);rank=len(DomainMatrix.from_Matrix(T).convert_to(s.QQ_I).rref()[1]);print(name,'DEG',n,'DIM',4**n-rank,flush=True)
