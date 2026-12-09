import json,sympy as s,time
from pathlib import Path
j=json.load(open('work/281_cycle_polynomial_pf.json'));t=s.symbols('t:7');x=s.Symbol('x');pp=list(map(s.sympify,j['pf8']));out=[]
for val in[1,2,-1,s.Rational(1,2)]:
 start=time.monotonic();G=s.groebner([s.expand(p.subs(x,val))for p in pp],*t,extension=s.I);print('x',val,'seconds',time.monotonic()-start,'GB',len(G),'degrees',sorted(set(s.Poly(p,*t).total_degree()for p in G)),flush=True)
 out.append({'x':str(val),'GB':list(map(str,G))});Path('work/281_cycle_samples.json').write_text(json.dumps(out,indent=2)+'\n')
