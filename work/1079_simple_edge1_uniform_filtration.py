import sys,json;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from apolar_multivariate_filtration import certify_apolar_multivariate_filtration
D=build_model(True,'simple3_flag_edge_eps1');n,p=s.symbols('n p');den=(1-4*n)**2-8*n*p;epsilon=1-6*n+8*n*n-4*n*p;r=1/den;vals={0:r,1:1,6:2*r*n,7:-s.Rational(1,2),9:2*n,10:s.Rational(1,2)-2*n,11:1-2*n,12:p,13:n};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.cancel);W=(D['frame']*C*D['frame'].T).applyfunc(s.cancel);filtration={15:(7,3,15),7:(3,2,7),3:(2,0,9),9:(1,3,3),1:(0,0,1),2:(0,1,2)};report=certify_apolar_multivariate_filtration(list(W),(n,p),filtration,den*epsilon,(0,0));Path('work/1079_simple_edge1_uniform_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n');print('ALL_TWO_PARAMETER_FILTRATION_PASS',report['unit_minors'],flush=True)
