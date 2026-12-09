import sys;sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
from exact_gaussian_univariate import GaussianUnivariateField
D=build_model(True,'simple3_flag_edge_eps0');y=s.Symbol('y');K=GaussianUnivariateField(y)
for ep in(0,1):
 vals={0:1,1:1,5:ep,6:(1-2*y*y-y**4)/(4*y*y),7:(y*y-1)/(2*y),8:y,9:-ep,10:(3*y**4+2*y*y+1)/(4*y*y),11:(1-y*y)/2,13:-(y*y+1)/4,14:(y**4+1)/(2*y)};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.cancel);pf=s.factor(D['pfaffian'].as_expr().subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}));print('PF',ep,pf,flush=True);assert pf==1;assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(D['frame']*C[:,:6]).applyfunc(s.cancel).applyfunc(s.expand);rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a in range(4)for b in range(4)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,5);print('EP',ep,'H',dims,flush=True)
