import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
r=json.load(open('work/301_line_k3.json'))[5];C=s.Matrix(r['C']);u=s.symbols('u:12');D=s.diag(*([1]*5+[s.I]*6));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(p))for p in r['U']],*K);y=s.symbols('y');normal={u[1]:0,u[2]:0,u[5]:0,u[8]:1,u[9]:y,u[10]:0,u[11]:0,u[3]:2*(1-y)*u[4]};print('NORMAL_PF',set(str(s.factor(s.sympify(p).subs(normal,simultaneous=True)))for p in r['pfaffians']),flush=True);print('NORMAL_H',[s.factor(s.sympify(p).subs(normal,simultaneous=True))for p in r['H']],flush=True)
for name,sub,free in [('y2',dict.fromkeys(u,0)|{u[0]:u[0],u[8]:1,u[9]:2},[u[0]]),('y1plusi',dict.fromkeys(u,0)|{u[3]:-2*s.I*u[4],u[4]:u[4],u[7]:u[7],u[8]:1,u[9]:1+s.I},[u[4],u[7]]),('y1minusi',dict.fromkeys(u,0)|{u[3]:2*s.I*u[4],u[4]:u[4],u[7]:u[7],u[8]:1,u[9]:1-s.I},[u[4],u[7]])]:
 F=(Z*D*C.subs(sub,simultaneous=True)*D).applyfunc(s.expand);T3=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));rr=DomainMatrix.from_Matrix(F.T).convert_to(s.QQ_I.frac_field(*free)).rref()[0].to_Matrix();rank=len(DomainMatrix.from_Matrix(T3).convert_to(s.QQ_I.frac_field(*free)).rref()[1]);print(name,'A3',64-rank,'R',rr[:6,:],flush=True)
