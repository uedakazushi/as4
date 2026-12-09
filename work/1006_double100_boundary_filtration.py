import sys;sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
from apolar_polynomial_filtration import certify_apolar_polynomial_filtration
D=build_model(True,'double3_lambda100');u=s.Symbol('u');values={2:1,4:-2,5:u,9:2,13:1};C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(D['symbols'])});W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);f={1:(0,0,1),3:(1,1,9),7:(3,2,7),9:(1,3,3),15:(7,3,15)};rr=certify_apolar_polynomial_filtration(list(W),u,f);print('UNIFORM_PASS',rr,flush=True)
