import json,itertools,time
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy.polys.rings import ring
j=json.load(open('work/281_cycle_polynomial_B.json'));B=s.Matrix(j['B']);t=s.symbols('t:7');x=s.Symbol('x');rr,*vv=ring(t,s.QQ_I.frac_field(x));BB=[[rr.from_expr(e)for e in row]for row in B[:5,:].tolist()];start=time.monotonic()
@lru_cache(None)
def det(cols):
 if not cols:return rr.one
 k=len(cols)-1
 return sum(((-1)**(k+j)*BB[k][col]*det(cols[:j]+cols[j+1:])for j,col in enumerate(cols)),rr.zero)
mm=[det(ix)for ix in itertools.combinations(range(11),5)];print('minors',time.monotonic()-start,'nonzero',sum(bool(m)for m in mm),flush=True)
Path('work/281_cycle_symmetric_minors.json').write_text(json.dumps({'symmetric5_minors':[str(m.as_expr())for m in mm]},indent=2)+'\n')
g=rr.zero
for m in mm:
 if m:
  g=g.gcd(m)
  if g.is_ground:break
print('gcd',s.factor(g.as_expr()),'seconds',time.monotonic()-start,flush=True)
