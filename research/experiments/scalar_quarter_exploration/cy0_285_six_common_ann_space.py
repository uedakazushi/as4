import json,sympy as s
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
x,y=s.symbols('x y');z=s.symbols('z:10');t=s.symbols('t:7');chart=json.load(open('work/284_six_charts.json'))[0];B=s.Matrix(chart['B11']).subs(dict(zip(map(s.sympify,chart['free_variables']),t)),simultaneous=True).subs({t[2]:0,t[3]:-t[1]/y,t[6]:t[4]/y},simultaneous=True).applyfunc(s.cancel);vv=[t[k]for k in[0,1,4,5]];rr,*_=ring(vv,s.QQ_I.frac_field(x,y));BB=[[rr.from_expr(q)for q in row]for row in B.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
r=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];h=[s.factor(sum((r[j]*BB[j][5+k]for j in range(5)),rr.zero).as_expr())for k in range(6)];print('common space H',h,flush=True);Path('work/285_six_common_ann_space.json').write_text(json.dumps({'B':B.tolist(),'cubics':list(map(str,h))},indent=2,default=str)+'\n')
