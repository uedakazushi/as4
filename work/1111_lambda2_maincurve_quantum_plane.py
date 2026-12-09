import sys,json;sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_lambda2');n=s.Symbol('n');vals={int(j):s.sympify(co,locals={'n':n})for j,co in json.loads(Path('work/1104_lambda2_maincurves_report.json').read_text())[0]['coordinates'].items()};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])}).applyfunc(s.cancel);G=(C[6:,:6]*C[:6,:6].inv()).applyfunc(s.factor);M0=G[[0,1,3],3:6];M1=G[[2,4,5],3:6];print('M0',M0,'M1',M1,flush=True);print('KERNEL',M0.nullspace(),flush=True)
for c in M0.nullspace():print('C',c,'H',M1*c,'CROSS',c.cross(M1*c).applyfunc(s.factor),flush=True)
print('GRAPH',G,flush=True)
