import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_grassmann import chart
D=build_model(False,'simple3_lambda3');C=chart(D,'odd');V=C['V'];print('LOW',[(j,str(V[j]))for j in(0,1,6)],flush=True);print('V',list(map(str,V)),flush=True);ys=s.symbols('y:5');sol=s.solve([V[0],V[1]],list(ys),dict=True);print('SOLVEALLZERO',sol,flush=True);solone=s.solve([V[0]],list(ys),dict=True);print('SOLVEONEZERO',solone,flush=True)
Path('work/1297_lambda3_F0_lowzero_Grassmann_charts_report.json').write_text(json.dumps({'V':list(map(str,V)),'allzero_solutions':[{str(k):str(v)for k,v in row.items()}for row in sol],'onezero_solutions':[{str(k):str(v)for k,v in row.items()}for row in solone]},indent=2)+'\n')
