import sys;sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
D=build_model(True,'double3_lambda110');K=s.QQ_I
for sign in(1,-1):
 vals={1:1,2:sign,3:1,4:1,5:s.Rational(1,2),7:-2*sign,9:2*sign,11:4,12:-2,13:sign};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.expand);S=C[:6,:6];print('SS',sign,s.factor(S.det()),flush=True);assert(C[6:,6:]-C[6:,:6]*S.inv()*C[:6,6:]).applyfunc(s.expand)==s.zeros(6);R=(D['frame']*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);rank=len(M.rref()[1]);print('A3',64-rank,flush=True)
 if rank==44:
  rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a in range(4)for b in range(4)if R[4*a+b,j]!=0]for j in range(6)];dims,stage=hilbert(rels,K,5);print('H',dims,flush=True)
