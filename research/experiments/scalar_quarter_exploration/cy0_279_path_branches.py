import json,sympy as s
from pathlib import Path
j=json.load(open('work/279_path_clean.json'));B=s.Matrix(j['B']);t=s.symbols('t:7');p=list(map(s.sympify,j['GB']));cases={'A':{t[6]:1,t[2]:0,t[5]:0},'B':{t[6]:0,t[2]:1,t[3]:-t[5]},'C1':{t[6]:0,t[2]:0,t[5]:0},'C2':{t[6]:0,t[2]:0,t[5]:1,t[3]:-1},'C3p':{t[6]:0,t[2]:0,t[5]:1,t[3]:-1+s.I},'C3m':{t[6]:0,t[2]:0,t[5]:1,t[3]:-1-s.I}}
out=[]
for name,sub in cases.items():
 v=[x for x in t if x not in sub];G=s.groebner([s.expand(f.subs(sub))for f in p],*v,extension=s.I);print(name,'free',v,flush=True)
 for f in G:print(' ',s.factor(f),flush=True)
 out.append({'case':name,'substitution':{str(k):str(v)for k,v in sub.items()},'GB':list(map(str,G))})
Path('work/279_path_branches.json').write_text(json.dumps(out,indent=2)+'\n')
