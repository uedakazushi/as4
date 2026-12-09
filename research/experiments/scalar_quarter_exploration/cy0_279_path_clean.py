import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_quarter_three_commutators_complete import pf
j=json.load(open('certificates/scalar_quarter_four_point_projection_kernels_certificate.json'));r=next(r for r in j['all10_support_charts']if r['case']=='path');B=s.Matrix(r['B']);tt=s.symbols('t:7');start=time.monotonic();pp=[s.factor(pf(B.extract(I,I)))for I in itertools.combinations(range(11),8)];G=s.groebner([p for p in pp if p],*tt,extension=s.I);print('GB seconds',time.monotonic()-start,len(G),flush=True)
for p in G:print(s.factor(p),flush=True)
Path('work/279_path_clean.json').write_text(json.dumps({'B':r['B'],'pf8':list(map(str,pp)),'GB':list(map(str,G))},indent=2)+'\n')
