import sys,json;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from apolar_polynomial_filtration import certify_apolar_polynomial_filtration
D=build_model(True,'simple3_flag_edge_eps0');u=s.Symbol('u');vals={0:1,1:u,5:1,6:1,9:u,10:-1,11:-2,12:(1-u)/u};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])});W=(D['frame']*C*D['frame'].T).applyfunc(s.cancel)
f={15:(7,3,15),7:(3,2,7),3:(1,1,10),10:(2,3,3),2:(0,1,2),1:(0,0,1)};r=certify_apolar_polynomial_filtration(list(W),u,f,localization=u*(u+1),sample_value=2);Path('work/1065_simple_edge0_uniform_filtration_report.json').write_text(json.dumps(r,indent=2)+'\n');print('UNIFORM_LOCALIZED_FILTRATION_PASS',r['unit_minors'])
