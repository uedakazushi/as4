import sys;sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
D=build_model(True,'simple3_flag_edge_eps0');u=s.Symbol('u');cases=[('generic',{0:1,1:u,5:1,6:1,9:u,10:-1,11:-2,12:(1-u)/u}),('v12one',{0:1,1:1,6:-1,10:1,11:2,12:1}),('plus_v5one',{0:1,1:1,5:1,6:-1,9:1,10:1,11:2})]
for name,vals in cases:
 C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.cancel);assert C[:6,:6].det()!=0 and(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=s.QQ_I.frac_field(u)if name=='generic'else s.QQ_I;M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);E,piv=M.rref();r=len(piv);assert(M-M.extract(list(range(48)),list(piv))*E.extract(list(range(r)),list(range(64)))).is_zero_matrix;print(name,'A3',64-r,flush=True)
 if name!='generic'and r==44:
  rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a in range(4)for b in range(4)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,5);print(name,'H',dims,flush=True)
