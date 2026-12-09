import sys;sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'double3_flag_a_eps1');H,n,B=s.symbols('H n B');vals={1:4*H,2:-4*H,4:2*H-1,5:2-4*H,6:4*H-2+1/(2*H),10:-1/(2*H),11:2*n,13:n,14:B};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.cancel);S=C[:6,:6];print('P_DET',s.factor(S.det()),flush=True);J=(C[6:,6:]-C[6:,:6]*S.inv()*C[:6,6:]).applyfunc(s.factor);print('SCHUR',sorted(set(str(q)for q in J if q)),flush=True);P=s.factor(D['pfaffian'].as_expr().subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}));print('LOCALIZATION',s.factor(H*P-1),flush=True)
from sympy.polys.matrices import DomainMatrix
K=s.QQ_I.frac_field(H,n,B);R=(2*H*D['frame']*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);E,piv=M.rref();rank=len(piv);assert(M-M.extract(list(range(48)),list(piv))*E.extract(list(range(rank)),list(range(64)))).is_zero_matrix;print('GENERIC_CUBIC_RANK',rank,'A3',64-rank,flush=True)
