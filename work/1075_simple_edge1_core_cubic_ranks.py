import sys;sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_flag_edge_eps1');r,n,p=s.symbols('r n p')
for name,vals,K,clear in [('generic',{0:r,1:1,6:2*r*n,7:-s.Rational(1,2),9:2*n,10:s.Rational(1,2)-2*n,11:1-2*n,12:(r*(1-8*n+16*n*n)-1)/(8*r*n),13:n},s.QQ_I.frac_field(r,n),8*r*n),('nzero',{0:1,1:1,7:-s.Rational(1,2),10:s.Rational(1,2),11:1,12:p},s.QQ_I.frac_field(p),1)]:
 C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.cancel);pf=s.factor(D['pfaffian'].as_expr().subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}));print(name,'P',pf,flush=True);assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(clear*D['frame']*C[:,:6]).applyfunc(s.cancel).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);E,piv=M.rref();rank=len(piv);assert(M-M.extract(list(range(48)),list(piv))*E.extract(list(range(rank)),list(range(64)))).is_zero_matrix;print(name,'A3',64-rank,flush=True)
