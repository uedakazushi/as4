import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_model import build_model
D=build_model(False,'curvilinear22');cases={'curv22_A0':{0:1,1:1,6:s.Rational(-1,2),9:-1,15:1},'curv22_A1':{0:2,1:1,4:1,6:s.Rational(-1,2),9:s.Rational(-3,2),15:1}}
for name,values in cases.items():
 C=D['matrix'].subs({var:s.sympify(values.get(j,0))for j,var in enumerate(D['symbols'])});assert C[:6,:6].det()!=0 and(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6)
 R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);Path(f'work/707_{name}_relations.json').write_text(json.dumps({'relations':[[str(R[i,j])for i in range(16)]for j in range(6)]},indent=2)+'\n');print('CURV22_EXACT_RANK6_PASS',name,flush=True)
