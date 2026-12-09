from pathlib import Path
text=Path('work/explore581_cubic_coordinate_basis.py').read_text();start=text.index("u=s.Symbol('u')");end=text.index('start=time.monotonic()',start)
text=text[:start]+'''import sys;sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
u=s.Symbol('n');K=s.QQ_I;ii=K.from_sympy(s.I);D0=build_model(True,'simple3_lambda2');vals={int(j):s.sympify(co,locals={'n':s.Integer(0)})for j,co in json.loads(Path('work/1104_lambda2_maincurves_report.json').read_text())[0]['coordinates'].items()};C=D0['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D0['symbols'])});RR=(D0['frame']*C[:,:6]).applyfunc(s.expand);D={'relations':[[str(q)for q in RR[:,j]]for j in range(6)]};P=s.eye(4)
'''+text[end:];text=text.replace('deg<=14','deg<=10').replace('>70','>40').replace('completed=False;break','completed=False;break').replace('while queue:','while queue:\n if len(G)>150:completed=False;break').replace('complete_through_degree14','complete_through_degree10').replace('581_nc_cubic_coordinates','1116_lambda2_maincurve_NCGB_report');Path('work/1116_lambda2_maincurve_NCGB.py').write_text(text)
