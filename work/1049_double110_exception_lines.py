import sys;sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'double3_lambda110');A=s.Symbol('A');K=s.QQ_I.frac_field(A)
for sig in(1,-1):
 vals={0:1,1:1,2:sig,3:A,4:A,5:A/2,7:-2*sig,9:2*sig,11:4,12:-2,13:sig,14:-2};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.expand);print('SS',sig,s.factor(C[:6,:6].det()),flush=True);J=(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.factor);print('SCHUR',set(map(str,J)),flush=True)
 if J!=s.zeros(6):continue
 R=(D['frame']*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);E,piv=M.rref();r=len(piv);assert(M-M.extract(list(range(48)),list(piv))*E.extract(list(range(r)),list(range(64)))).is_zero_matrix;print('RANK',sig,r,'A3',64-r,flush=True)
