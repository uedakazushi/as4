import sys;sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
A,B=s.symbols('A B');K=s.QQ_I.frac_field(A,B)
for name,sign in [('double3_lambda110',1),('double3_lambda110',-1),('double3_lambda100',0)]:
 D=build_model(True,name);sv=D['symbols']
 if sign:
  n=(1+sign*s.I)/4;values={4:2*sign*s.I*A,5:A,7:1-2*n,9:sign*s.I,13:n,14:B}
 else:values={2:A,4:-2,5:B,9:2,13:1}
 C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.expand);S=C[:6,:6];print(name,sign,'SS',s.factor(S.det()),flush=True);assert(C[6:,6:]-C[6:,:6]*S.inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(D['frame']*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);E,piv=M.rref();rank=len(piv);assert(M-M.extract(list(range(48)),list(piv))*E.extract(list(range(rank)),list(range(64)))).is_zero_matrix;print(name,sign,'RANK',rank,'A3',64-rank,flush=True)
