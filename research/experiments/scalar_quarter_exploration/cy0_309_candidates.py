import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
p=json.load(open('work/309_l_bc_constant.json'))
for name,ix,sd,free in [('zero0A',0,{0:0,2:0,3:0,4:'-u5',6:0},[1,5]),('zero1A',1,{1:0,2:'u5',3:0,4:0},[0,5,6]),('zero1B',1,{1:0,2:0,3:0,5:0},[0,4,6]),('p0A',4,{0:'-u2',1:0,3:0,4:'-u6',5:0},[2,6])]:
 rec=p[ix];u=s.symbols('u:7');sub={u[k]:s.sympify(v)for k,v in sd.items()};C=s.Matrix(rec['C']).subs(sub,simultaneous=True);Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in rec['U']],*K);D=s.diag(*([1]*5+[s.I]*6));F=(Z*D*C*D).applyfunc(s.expand);T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));dom=s.QQ_I.frac_field(*[u[j]for j in free]);rank=len(DomainMatrix.from_Matrix(T).convert_to(dom).rref()[1]);print(name,'A3',64-rank,'H',[s.factor(s.sympify(h).subs(sub,simultaneous=True))for h in rec['H']],flush=True)
 print('R',DomainMatrix.from_Matrix(F.T).convert_to(dom).rref()[0].to_Matrix()[:6,:],flush=True)
