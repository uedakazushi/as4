import sys;sys.path.insert(0,'code')
import json
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from apolar_polynomial_filtration import certify_apolar_polynomial_filtration
D=build_model(True,'double3_flag_b_eps1');u=s.Symbol('u');vals={0:2*u,1:1,6:2*u,7:-1,9:1,10:s.Rational(1,2),11:1,12:s.Rational(1,2)};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])});W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);r=certify_apolar_polynomial_filtration(list(W),u,{1:(0,0,1),3:(1,1,9),7:(3,2,7),9:(1,3,3),15:(7,3,15)});Path('work/993_b1_uniform_report.json').write_text(json.dumps(r,indent=2)+'\n');print('UNIFORM_ALL_VALUES_PASS',r['unit_minors'])
