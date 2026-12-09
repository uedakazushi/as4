import json,sympy as s
from pathlib import Path
j=json.load(open('work/281_cycle_polynomial_pf.json'));t=s.symbols('t:7');x=s.Symbol('x');a,b,p,d,e,f,g=t;pp=[s.sympify(v).subs(x,1)for v in j['pf8']];out=[]
for name,sub in [('u0',{a:0,b:0}),('v0',{e:0,g:0})]:
 vv=[v for v in t if v not in sub];G=s.groebner([s.expand(q.subs(sub))for q in pp],*vv,extension=s.I);print(name,flush=True)
 for q in G:print(s.factor(q),flush=True)
 z=s.Symbol('z');GG=s.groebner(list(G)+[z*(p-d-f)-1],z,*vv,extension=s.I);elim=[q for q in GG if not q.has(z)];print('saturation',list(map(s.factor,elim)),flush=True)
 out.append({'case':name,'sub':{str(k):str(v)for k,v in sub.items()},'GB':list(map(str,G)),'saturation_s_nonzero':list(map(str,elim))})
Path('work/282_cycle_plus_branches.json').write_text(json.dumps(out,indent=2)+'\n')
