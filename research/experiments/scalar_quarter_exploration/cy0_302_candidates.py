import json,sympy as s,sys
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
rows=json.load(open('work/302_line_k3.json'));lam,h,v=s.symbols('lam h v')
for name,ix,sd,free in [('nd_full',3,{4:-1,5:1},[]),('nd_one_A',1,{3:s.Rational(1,2),5:lam,6:1,7:h},[lam,h]),('nd_one_Bplus',1,{1:v,2:(1-s.I)*v*h,3:s.Rational(1,2),5:(-1+s.I)/2,6:1,7:h},[v,h]),('nd_one_Bminus',1,{1:v,2:(1+s.I)*v*h,3:s.Rational(1,2),5:(-1-s.I)/2,6:1,7:h},[v,h])]:
 rec=rows[ix];u=s.symbols('u:'+str(rec['kernel_dimension']));sub=dict.fromkeys(u,0)|{u[j]:q for j,q in sd.items()};C=s.Matrix(rec['C']);Z=s.Matrix.hstack(*[tensor_quad(s.sympify(p))for p in rec['U']],*K);D=s.diag(*([1]*5+[s.I]*6));F=(Z*D*C.subs(sub,simultaneous=True)*D).applyfunc(s.expand);dom=s.QQ_I.frac_field(*free)if free else s.QQ_I;T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));rank=len(DomainMatrix.from_Matrix(T).convert_to(dom).rref()[1]);R=DomainMatrix.from_Matrix(F.T).convert_to(dom).rref()[0].to_Matrix();print(name,'A3',64-rank,'R',R[:6,:],flush=True)
