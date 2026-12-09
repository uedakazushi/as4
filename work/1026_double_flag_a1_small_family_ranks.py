import sys;sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'double3_flag_a_eps1');n,B=s.symbols('n B');K=s.QQ.algebraic_field(s.I,s.sqrt(2)).frac_field(n,B)
for sign in(1,-1):
 t=1+sign*s.sqrt(2);values={2:-2*t,5:t+1,10:t,11:2*t*n,13:n,14:B};C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.expand);S=C[:6,:6];print('SS',sign,s.simplify(S.det()),flush=True);assert(C[6:,6:]-C[6:,:6]*S.inv()*C[:6,6:]).applyfunc(s.simplify)==s.zeros(6);R=(D['frame']*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);E,piv=M.rref();r=len(piv);assert(M-M.extract(list(range(48)),list(piv))*E.extract(list(range(r)),list(range(64)))).is_zero_matrix;print('RANK',sign,r,'A3',64-r,flush=True)
