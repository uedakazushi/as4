import json,sympy as s
from pathlib import Path
j=json.load(open('work/280_paw_clean.json'));B=s.Matrix(j['B']);t=s.symbols('t:7');p=list(map(s.sympify,j['GB']));out=[]
for name,sub in [('X',{t[4]:0,t[5]:0}),('Y',{t[0]:0,t[3]:0})]:
 v=[x for x in t if x not in sub];G=s.groebner([s.expand(f.subs(sub))for f in p],*v,extension=s.I);print(name,flush=True)
 for f in G:print(s.factor(f),flush=True)
 F=2*t[0]*t[6]+t[2]*t[3]-2*t[3]**2 if name=='X'else 2*t[1]*t[4]-2*t[1]*t[5]+t[2]*t[5]-2*t[5]**2
 for k in[2,3,4]:print('Fpower',k,s.factor(G.reduce(s.expand(F**k))[1]),flush=True)
 out.append({'case':name,'sub':{str(k):str(v)for k,v in sub.items()},'GB':list(map(str,G)),'F':str(F)})
Path('work/280_paw_branches.json').write_text(json.dumps(out,indent=2)+'\n')
