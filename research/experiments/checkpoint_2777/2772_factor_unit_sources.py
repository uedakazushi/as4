from pathlib import Path
import json,sympy as s
x,r,z=s.symbols('x r z',real=True);local={'x':x,'r':r,'z':z,'I':s.I};d=json.loads(Path('work/2770_surface_raw_cover.json').read_text());cases=[v for v in d['saturations']if v.get('passed')];assert len(cases)==5
# Reuse controlled coefficient-before-monomial serialization, without launching the lift generator.
code=Path('work/2771_surface_unit_lifts.py').read_text();fragment=code[code.index('def serpoly('):code.index('def sparse(')];exec(fragment)
c=cases[1];source='ring R=(0,ii),(x,r,z),dp;minpoly=ii^2+1;short=0;\n'
for k,poly in enumerate(c['polynomials']):
 source+='poly f'+str(k)+'='+serpoly(s.sympify(poly,locals=local))+';\nlist F'+str(k)+'=factorize(f'+str(k)+');print("FACTOR_CASE_'+str(k)+'");\nfor(int j=1;j<=ncols(F'+str(k)+'[1]);j++){print(deg(F'+str(k)+'[1][j]));};print(F'+str(k)+'[2]);\n'
Path('work/2772_factor_unit_sources.sing').write_text(source+'quit;\n')
