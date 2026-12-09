import json,sympy as s
from pathlib import Path
x=s.Symbol('x');t=s.symbols('t:7');hh=list(map(s.sympify,json.load(open('work/283_five_commutator_cubics.json'))['six_cubics']));out=[]
for rec in json.load(open('work/283_five_samples.json')):
 G=s.groebner(list(map(s.sympify,rec['GB'])),*t,extension=s.I);ans=[]
 for h in hh:
  h=s.expand(h.subs(x,rec['x']));ans.append([G.reduce(s.expand(v*h))[1]==0 for v in t])
 print('x',rec['x'],'linear_annihilators',ans,flush=True);out.append({'x':rec['x'],'coordinate_linear_annihilators':ans})
Path('work/283_five_linear_annihilators.json').write_text(json.dumps(out,indent=2)+'\n')
