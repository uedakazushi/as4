import sys;sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
D=build_model(True,'double3_lambda110');K=s.QQ_I
for sig in(1,-1):
 vals={0:1,1:1,2:-2*sig,3:-sig,4:sig,5:s.Rational(sig,2),7:2*sig,8:sig,11:3,12:-2,14:-2};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.expand);S=C[:6,:6];print('SS',sig,s.factor(S.det()),flush=True);assert(C[6:,6:]-C[6:,:6]*S.inv()*C[:6,6:]).applyfunc(s.expand)==s.zeros(6);R=(D['frame']*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);r=len(M.rref()[1]);print('A3',64-r,flush=True)
 if r==44:
  rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a in range(4)for b in range(4)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,6);print('H',dims,flush=True)
