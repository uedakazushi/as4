"""Exact Pfaffian coefficient module over Q[x,y]; discovery, not coverage."""
import json,time,itertools
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy.polys.rings import ring
start=time.monotonic();x,y=s.symbols('x y');t=s.symbols('t:7')
src=json.load(open('work/285_six_polynomial_chart.json'));C=s.Matrix(src['C'])
domain=s.QQ.poly_ring(x,y);rr,*_=ring(t,domain);BB=[[rr.from_expr(v) for v in row] for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),rr.zero)
pol=[];div=[];indices=list(itertools.combinations(range(11),8))
for ix in indices:
 p=pf(ix);g=s.factor(s.gcd_list([domain.to_sympy(c) for c in p.values()]))
 # Only x,y,y-1 are units on this chart. Keep every other factor.
 unit=s.S.One
 if g:
  coeff,factors=s.factor_list(g);unit=coeff
  for f,e in factors:
   if f in [x,y,y-1]:unit*=f**e
 pol.append({m:s.cancel(domain.to_sympy(c)/unit) for m,c in p.items()});div.append(str(unit))
print('Pfaffians',len(pol),'seconds',time.monotonic()-start,flush=True)
h=s.cancel(s.sympify(src['H'][0])/s.sympify(src['H_contents'][0]));target=[s.Poly(s.expand(t[j]*h),*t).as_dict() for j in [1,2,3,4,6]]
mons=sorted(set(m for p in pol+target for m in p),reverse=True);mi={m:i for i,m in enumerate(mons)}
def sf(v):return str(v).replace('**','^')
lines=['ring r=0,(x,y),dp;','short=0;','option(redSB);',f'matrix A[{len(mons)}][165];']
for j,p in enumerate(pol):
 for m,c in p.items():lines.append(f'A[{mi[m]+1},{j+1}]={sf(c)};')
lines+=['module M=A;',f'matrix T[{len(mons)}][5];']
for j,p in enumerate(target):
 for m,c in p.items():lines.append(f'T[{mi[m]+1},{j+1}]={sf(c)};')
lines+=['module N=T;','print("DATA_READY");']
Path('work/285_parameter_module_data.sing').write_text('\n'.join(lines)+'\n')
Path('work/285_parameter_module.json').write_text(json.dumps({'ring':'QQ[x,y]','chart':'x*y*(y-1)!=0','monomials':mons,'pf_indices':indices,'pf_divisors':div,'pf_coefficients':[{str(mi[m]):str(c) for m,c in p.items()} for p in pol],'target_indices':[1,2,3,4,6],'H0_normalized':str(h),'target_coefficients':[{str(mi[m]):str(c) for m,c in p.items()} for p in target]},indent=2)+'\n')
print('exported',len(mons),'rows','seconds',time.monotonic()-start,flush=True)
