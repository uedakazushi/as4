import json,sympy as s
from pathlib import Path
x=s.Symbol('x');t=s.symbols('t:7');a,b,p,d,e,f,g=t
src=json.load(open('work/283_five_polynomial_pf.json'));B=s.Matrix(src['B']).subs(x,-1);pp=[s.expand(s.sympify(q).subs(x,-1))for q in src['pf8']];hh=[s.expand(s.sympify(q).subs(x,-1))for q in json.load(open('work/283_five_commutator_cubics.json'))['six_cubics']]
G=s.groebner(list(map(s.sympify,json.load(open('work/283_five_samples.json'))[-1]['GB'])),*t,extension=s.I);assert G.reduce(s.expand((b*g-d*f)**2))[1]==0;assert all(G.reduce(s.expand(p*h))[1]==0 for h in hh);out=[]
for name,sub in [('f1',{p:0,f:1,d:b*g}),('g1',{p:0,f:0,g:1,b:0}),('fg0',{p:0,f:0,g:0})]:
 vv=[v for v in t if v not in sub];GG=s.groebner([s.expand(q.subs(sub,simultaneous=True))for q in pp],*vv,extension=s.I);print(name,'vars',vv,'GB',len(GG),flush=True)
 for q in GG:print(s.factor(q),flush=True)
 H=[s.factor(h.subs(sub,simultaneous=True))for h in hh];print('cubics',H,flush=True)
 out.append({'case':name,'sub':{str(k):str(v)for k,v in sub.items()},'GB':list(map(str,GG)),'cubics':list(map(str,H))});Path('work/283_five_minus_branches.json').write_text(json.dumps(out,indent=2)+'\n')
