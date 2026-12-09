import json,sympy as s,itertools,time
from pathlib import Path
from functools import lru_cache
from sympy.polys.rings import ring
z=s.symbols('z:10');src=json.load(open('work/284_six_charts.json'))[2];B=s.Matrix(src['B11']);D=s.diag(*([1]*5+[-s.I]*6));C=(4*D*B*D).applyfunc(s.expand);rr,*_=ring(z,s.QQ);BB=[[rr.from_expr(q)for q in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
pol=[pf(ix).as_expr()for ix in itertools.combinations(range(11),8)];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];hh=[sum((rad[j]*BB[j][5+k]for j in range(5)),rr.zero).as_expr()for k in range(6)]
pol=[s.Poly(p,*z).primitive()[1].as_expr() for p in pol if p];hh=[s.Poly(h,*z).primitive()[1].as_expr()for h in hh]
lines=['ring r=0,('+','.join(map(str,z))+'),dp;','short=0;','ideal I='+','.join(str(p).replace('**','^')for p in pol)+';','ideal H='+','.join(str(p).replace('**','^')for p in hh)+';','print("KERNEL10_READY");']
Path('work/285_kernel10_data.sing').write_text('\n'.join(lines)+'\n');Path('work/285_kernel10.json').write_text(json.dumps({'C':C.tolist(),'pf8':list(map(str,pol)),'H':list(map(str,hh))},indent=2,default=str)+'\n');print('DONE',len(pol),len(hh))
