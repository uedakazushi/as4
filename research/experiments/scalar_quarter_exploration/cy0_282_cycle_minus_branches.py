import json,sympy as s
from pathlib import Path
j=json.load(open('work/281_cycle_polynomial_pf.json'));t=s.symbols('t:7');x=s.Symbol('x');a,b,p,d,e,f,g=t;B=s.Matrix(j['B']).subs(x,-1);pp=[s.sympify(v).subs(x,-1)for v in j['pf8']];out=[]
cases={'d1':{p:0,d:1,b:a*f,e:g*f},'f1':{p:0,d:0,f:1,a:0,g:0},'middle0':{p:0,d:0,f:0}}
for name,sub in cases.items():
 polys=[s.expand(q.subs(sub,simultaneous=True))for q in pp];v=sorted(set().union(*(q.free_symbols for q in polys)),key=str);G=s.groebner([q for q in polys if q],*v,extension=s.I);print(name,'vars',v,flush=True)
 for q in G:print(s.factor(q),flush=True)
 out.append({'case':name,'substitution':{str(k):str(v)for k,v in sub.items()},'GB':list(map(str,G))})
Path('work/282_cycle_minus_branches.json').write_text(json.dumps(out,indent=2)+'\n')
