import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
from verify_scalar_quarter_three_commutators_complete import pf
D=json.loads(Path('work/261_smooth_conic.json').read_text());out=[]
for r in D:
 if len(r['kernel'])!=7:continue
 B=s.Matrix([[s.sympify(v) for v in row] for row in r['B']]);ts=s.symbols('t:7')
 if r['case']=='outside0':
  cases=[('nonisotropic',{ts[4]:0,ts[6]:0,ts[5]:-s.Rational(1,2)-ts[3]},[ts[0],ts[1],ts[2],ts[3]]),('isotropic',{ts[4]:-s.Rational(1,4),ts[6]:0,ts[5]:-ts[3]},[ts[0],ts[1],ts[2],ts[3]])]
 else:cases=[('full',{},list(ts))]
 for name,sub,pars in cases:
  F=B.subs(sub);pol=[s.factor(pf(F.extract(I,I))) for I in combinations(range(10),8)];vals=list(set(p for p in pol if p));print(r['case'],name,'pf8 count',len(vals),flush=True)
  G=s.groebner(vals,*pars,extension=s.I);print('G',G,flush=True)
  out.append({'case':r['case'],'chart':name,'substitution':str(sub),'pf8':list(map(str,pol)),'Groebner':str(G)})
Path('work/261_conic_rank.json').write_text(json.dumps(out,indent=2)+'\n')
