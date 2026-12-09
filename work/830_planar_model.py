import json
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import sympy as s
from sympy.polys.rings import ring
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K

def model(name):
 records=json.loads(Path('work/828_planar_four_kernels.json').read_text())+json.loads(Path('research_inputs/scalar_quarter_planar_four_projection_kernels.json').read_text());rec=next(r for r in records if r['name']==name);N=s.Matrix([[s.Rational(c)for c in row]for row in rec['kernel']]);symbols=s.symbols('v:18');R,*v=ring(list(symbols),s.QQ);pairs=list(combinations(range(12),2));C=[[R.zero for _ in range(12)]for _ in range(12)];CC=s.zeros(12)
 for j,(a,b)in enumerate(pairs):
  pp=sum((R.domain.from_sympy(N[j,k])*v[k]for k in range(18)),R.zero);C[a][b]=pp;C[b][a]=-pp;CC[a,b]=pp.as_expr();CC[b,a]=-CC[a,b]
 @lru_cache(None)
 def pf(ids):
  if not ids:return R.one
  return sum(((-1)**(j+1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),R.zero)
 gens={}
 for ids in combinations(range(12),8):
  pp=pf(ids)
  if pp:pp=pp.monic();gens[tuple(pp.terms())]=pp
 Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q,locals=dict(zip('abcd',Y))))for q in rec['quadrics']],*[s.I*kk for kk in K]);return dict(ring=R,variables=v,symbols=symbols,kernel=N,free_pairs=rec['free_pairs'],matrix=CC,frame=Z,generators=list(gens.values()),pfaffian=pf(tuple(range(6))))
