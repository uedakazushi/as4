import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r=json.load(open('work/301_line_k3.json'))[5];C=s.Matrix(r['C']);u=s.symbols('u:12');D=s.diag(*([1]*5+[s.I]*6));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(p))for p in r['U']],*K);sub=dict.fromkeys(u,0)|{u[0]:u[0],u[3]:2*u[4],u[4]:u[4],u[5]:u[5],u[8]:1,u[10]:u[10]};F=(Z*D*C.subs(sub,simultaneous=True)*D).applyfunc(s.expand);free=[u[0],u[4],u[5],u[10]];T3=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));print('RANK',len(DomainMatrix.from_Matrix(F).convert_to(s.QQ_I.frac_field(*free)).rref()[1]),flush=True);rr=DomainMatrix.from_Matrix(F.T).convert_to(s.QQ_I.frac_field(*free)).rref()[0].to_Matrix();print('R',rr[:6,:],flush=True);print('A3',64-len(DomainMatrix.from_Matrix(T3).convert_to(s.QQ_I.frac_field(*free)).rref()[1]),flush=True)
