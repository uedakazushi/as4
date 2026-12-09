import json,sympy as s
from pathlib import Path
x=s.Symbol('x');t=s.symbols('t:7');hh=list(map(s.sympify,json.load(open('work/283_five_commutator_cubics.json'))['six_cubics']));out=[]
for rec in json.load(open('work/283_five_samples.json')):
 G=s.groebner(list(map(s.sympify,rec['GB'])),*t,extension=s.I);ans=[]
 for h in hh:
  h=s.expand(h.subs(x,rec['x']));ans.append([G.reduce(s.expand(h**k))[1]==0 for k in[1,2,3]])
 print('x',rec['x'],'cubics powers123',ans,flush=True);out.append({'x':rec['x'],'powers123':ans})
Path('work/283_five_cubic_membership.json').write_text(json.dumps(out,indent=2)+'\n')
