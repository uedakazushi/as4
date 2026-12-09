import json,time,sys
from pathlib import Path
import sympy as s
r,t,a,b,c=s.symbols('r s a b c');loc={str(x):x for x in [r,t,a,b,c]};rec=json.loads(Path('work/1270_lambda3_conditional_flag010_report.json').read_text());mons=[a*a,a*b,a*c,b*b,b*c,c*c,1];Q=[s.cancel(sum(s.sympify(co,locals=loc)*m for co,m in zip(row,mons)))for row in rec['rref']];print('START',flush=True);G=s.groebner(Q,a,b,c,order='grevlex',domain=s.QQ.frac_field(r,t));print('GB',len(G.polys),flush=True);report={'scope':'ConditionalgenericaxisA!=0flag010only;notglobalcoverage.','basis':[str(s.factor(p.as_expr()))for p in G.polys]};Path('work/1275_lambda3_flag010_relative_groebner_report.json').write_text(json.dumps(report,indent=2)+'\n');print(*report['basis'],sep='\n',flush=True)
