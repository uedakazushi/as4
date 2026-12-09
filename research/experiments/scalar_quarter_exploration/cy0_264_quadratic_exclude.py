import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
from verify_scalar_quarter_three_commutators_complete import pf
out=[]
for r in json.loads(Path('work/264_line_transverse.json').read_text()):
 if not r['case'].startswith('quadratic'):continue
 B=s.Matrix([[s.sympify(v) for v in row] for row in r['matrix']]);t=s.symbols('t:2');pp=[s.factor(pf(B.extract(I,I))) for I in combinations(range(10),8)];G=s.groebner([p for p in pp if p],*t,extension=s.I);ss=s.factor(pf(B[:4,:4]));print(r['case'],'pfSS',ss,'G',G,flush=True)
 out.append({'case':r['case'],'pfSS':str(ss),'pf8_ideal':str(G),'pf8':list(map(str,pp))})
Path('work/264_quadratic_exclude.json').write_text(json.dumps(out,indent=2)+'\n')
