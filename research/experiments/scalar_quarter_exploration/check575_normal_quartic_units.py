import json,sympy as s
from pathlib import Path
u=s.Symbol('u');D=s.Poly(u*(1+4*u**4),u,domain=s.QQ_I);d=json.loads(Path('work/573_nc_normal_quartic.json').read_text());bad={}
def isunit(e):
 n,den=s.cancel(e).as_numer_denom()
 for value in[n,den]:
  p=s.Poly(value,u,domain=s.QQ_I)
  if p.is_zero:return False
  while p.degree()>0:
   g=s.gcd(p,D)
   if not g.degree():return False
   p=p.exquo(g)
 return True
for j,g in enumerate(d['basis']):
 lc=s.sympify(g['normalizing_coefficient']);print('LC',j,s.factor(lc),'UNIT',isunit(lc),flush=True)
 values=[c for w,c in g['polynomial']]+[c for i,l,r,c in g['reductions']]
 for value in values:
  e=s.sympify(value);den=s.cancel(e).as_numer_denom()[1]
  if not isunit(den):bad[str(den)]=1
for r in d['normal_quartic_commutators']:
 for i,l,rr,c in r['reductions']:
  den=s.cancel(s.sympify(c)).as_numer_denom()[1]
  if not isunit(den):bad[str(den)]=1
print('BAD_DENOMINATORS',list(bad),flush=True)
