import sys;sys.path.insert(0,'code')
import sympy as s
from itertools import product
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from apolar_filtration import certify_apolar_filtration
D=build_model(True,'double3_flag_bc');sv=D['symbols'];print('WEIGHTS',D['weights'],flush=True);print('DET012',s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in(0,1,2)]).det(),flush=True);vals={0:1,1:1,2:1,3:-s.Rational(1,2),5:-s.Rational(1,4),6:2,10:1,11:-2,12:-1,14:-s.Rational(1,2)};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(sv)});S=C[:6,:6];print('SSDET',s.factor(S.det()),flush=True);assert(C[6:,6:]-C[6:,:6]*S.inv()*C[:6,6:]).applyfunc(s.expand)==s.zeros(6);R=(D['frame']*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(s.QQ_I);E,piv=M.rref();print('A3',64-len(piv),flush=True)
if len(piv)!=44:raise SystemExit
W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);a=s.Symbol('a');f={1:(0,0,1),3:(1,1,9),7:(3,2,7),9:(1,3,3),15:(7,3,15)};rr=certify_apolar_filtration(s.Matrix(list(W)).xreplace({s.I:a*a}),a,f);print('FILTRATION_PASS',rr['ideal_dimensions'],flush=True)
