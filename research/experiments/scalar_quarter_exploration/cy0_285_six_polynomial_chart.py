import json,sympy as s
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
x,y=s.symbols('x y');t=s.symbols('t:7');chart=json.load(open('work/284_six_charts.json'))[0];B=s.Matrix(chart['B11']).subs(dict(zip(map(s.sympify,chart['free_variables']),t)),simultaneous=True);D=s.diag(*([1]*5+[-s.I]*6));C=(4*x*(y-1)*D*B*D).applyfunc(s.cancel);assert all(s.denom(q)==1 for q in C);domain=s.QQ.poly_ring(x,y);rr,*_=ring(t,domain);BB=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
r=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];hh=[sum((r[j]*BB[j][5+k]for j in range(5)),rr.zero)for k in range(6)];content=[s.factor(s.gcd_list([domain.to_sympy(c)for c in h.values()]))for h in hh];print('H contents',content,flush=True)
Path('work/285_six_polynomial_chart.json').write_text(json.dumps({'scaling':'C=4*x*(y-1)*diag(1^5,-i^6)*B*diag(1^5,-i^6)','C':C.tolist(),'H':list(map(lambda q:str(q.as_expr()),hh)),'H_contents':list(map(str,content))},indent=2,default=str)+'\n')
