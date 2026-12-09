import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
l=s.symbols('l');u=s.symbols('u:7')
for name,sub,vs in [('x1_e0',{l:-1,u[5]:-u[6],u[2]:u[3],u[1]:u[3],u[0]:0},[u[3],u[4],u[6]]),('x1_e1',{l:-1,u[0]:0,u[2]:0,u[3]:0,u[4]:0,u[1]:u[6],u[5]:-u[6]},[u[6]]),('x1_e1',{l:1,u[0]:0,u[2]:0,u[3]:0,u[4]:0,u[1]:-u[6],u[5]:-u[6]},[u[6]])]:
 rec=json.load(open('work/312_'+name+'_minimal_pf.json'));Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']],*K);D=s.diag(*([1]*5+[s.I]*6));F0=Z*D*s.Matrix(rec['Cr'])*D;F=F0.subs(sub,simultaneous=True).applyfunc(s.expand);print(name,sub,'FREE_QUOTIENT',F[[1,4,5],:]==s.zeros(3,11),flush=True);T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));dom=s.QQ_I.frac_field(*vs);rank=len(DomainMatrix.from_Matrix(T).convert_to(dom).rref()[1]);print('A3',64-rank,'H',[s.factor(s.sympify(h).subs(sub,simultaneous=True))for h in rec['H']],flush=True)
