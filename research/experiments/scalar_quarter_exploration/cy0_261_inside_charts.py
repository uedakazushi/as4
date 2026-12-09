import sys,json,sympy as s
from pathlib import Path
from itertools import combinations,product
sys.path.insert(0,'code')
from verify_scalar_quarter_three_commutators_complete import pf
r=json.loads(Path('work/261_smooth_conic.json').read_text())[-1];B=s.Matrix([[s.sympify(v) for v in row] for row in r['B']]);ts=s.symbols('t:7');records=[]
for name,rvec in [('middle',(0,-s.Rational(1,2),0)),('first',(s.Rational(1,2),0,0)),('first_last',(s.Rational(1,2),0,-s.Rational(1,4))),('last',(0,0,-s.Rational(1,4)))]:
 sub=dict(zip([ts[4],ts[6],ts[5]],rvec));C=B.subs(sub);pp=[s.factor(pf(C.extract(I,I))) for I in combinations(range(10),8)];G=s.groebner([p for p in pp if p],*ts[:4],extension=s.I);print(name,'G',G,flush=True)
 records.append({'case':name,'substitution':str(sub),'pf8':list(map(str,pp)),'Groebner':str(G)})
Path('work/261_inside_charts.json').write_text(json.dumps(records,indent=2)+'\n')
