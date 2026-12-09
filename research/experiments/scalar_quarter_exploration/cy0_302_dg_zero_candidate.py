import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
rec=json.load(open('work/302_line_k3.json'))[4];u=s.symbols('u:12');h=s.symbols('h');sub=dict.fromkeys(u,0)|{u[4]:1,u[5]:h,u[6]:1,u[8]:1,u[10]:-2};C=s.Matrix(rec['C']);D=s.diag(*([1]*5+[s.I]*6));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(p))for p in rec['U']],*K);F=(Z*D*C.subs(sub,simultaneous=True)*D).applyfunc(s.expand);T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));dom=s.QQ_I.frac_field(h);print('A3',64-len(DomainMatrix.from_Matrix(T).convert_to(dom).rref()[1]),flush=True);print('R',DomainMatrix.from_Matrix(F.T).convert_to(dom).rref()[0].to_Matrix()[:6,:],flush=True)
