import json,time,sympy as s
from pathlib import Path
j=json.load(open('work/281_cycle_polynomial_pf.json'));t=s.symbols('t:7');x=s.Symbol('x');pp=list(map(s.sympify,j['pf8']));start=time.monotonic();G=s.groebner([p for p in pp if p],*t,domain=s.QQ_I.frac_field(x),order='grevlex');print('grevlex',len(G),'seconds',time.monotonic()-start,flush=True)
Path('work/281_cycle_grevlex.json').write_text(json.dumps({'order':'grevlex','GB':list(map(str,G))},indent=2)+'\n')
mm=list(map(s.sympify,json.load(open('work/281_cycle_symmetric_minors.json'))['symmetric5_minors']));bad=[]
for k,m in enumerate(mm):
 if m and G.reduce(s.expand(m*m))[1]!=0:bad.append(k)
 if k%50==0:print('minor',k,'bad',len(bad),'seconds',time.monotonic()-start,flush=True)
print('totalbad',len(bad),flush=True);Path('work/281_cycle_grevlex_minors.json').write_text(json.dumps({'bad_indices':bad},indent=2)+'\n')
