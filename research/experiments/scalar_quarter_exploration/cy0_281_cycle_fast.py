import sys,json,itertools,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.rings import ring
j=json.load(open('certificates/scalar_quarter_four_point_projection_kernels_certificate.json'));r=next(r for r in j['all10_support_charts']if r['case']=='cycle');B=s.Matrix(r['B']);tt=s.symbols('t:7');x=s.Symbol('x');start=time.monotonic();domain=s.QQ_I.frac_field(x);rr,*vv=ring(tt,domain);BB=[[rr.from_expr(v)for v in row]for row in B.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
pp=[pf(ix)for ix in itertools.combinations(range(11),8)];print('pf_done',time.monotonic()-start,'cached',pf.cache_info(),flush=True);expr=[p.as_expr()for p in pp]
Path('work/281_cycle_pf.json').write_text(json.dumps({'B':r['B'],'pf8':list(map(str,expr))},indent=2)+'\n')
G=s.groebner([p for p in expr if p],*tt,domain=domain);print('GB seconds',time.monotonic()-start,len(G),flush=True)
for p in G:print(s.factor(p),flush=True)
Path('work/281_cycle_generic.json').write_text(json.dumps({'B':r['B'],'pf8':list(map(str,expr)),'GB':list(map(str,G))},indent=2)+'\n')
