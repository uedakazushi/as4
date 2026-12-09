import json,sympy as s
from pathlib import Path
j=json.load(open('work/283_five_polynomial_pf.json'));t=s.symbols('t:7');x=s.Symbol('x');a,b,p,d,e,f,g=t;pp=[s.sympify(q).subs(x,1)for q in j['pf8']];base=next(r for r in json.load(open('work/283_five_samples.json'))if r['x']==1);G=s.groebner(list(map(s.sympify,base['GB'])),*t,extension=s.I);F=d*(p+e-f);print('F^2 membership',G.reduce(s.expand(F*F))[1]==0,flush=True);out=[]
for name,sub in [('d0',{d:0}),('L0',{e:f-p})]:
 vv=[v for v in t if v not in sub];GG=s.groebner([s.expand(q.subs(sub))for q in pp],*vv,extension=s.I);print(name,'GB',len(GG),flush=True)
 for q in GG:print(s.factor(q),flush=True)
 out.append({'case':name,'sub':{str(k):str(v)for k,v in sub.items()},'GB':list(map(str,GG))});Path('work/283_five_one_branches.json').write_text(json.dumps(out,indent=2)+'\n')
