import sys,json,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
r=s.Symbol('r',real=True);B=GaussianMultivariateFunctionField(r);K=s.QQ_I.frac_field(r);d=json.load(open('work/2663_generic_four_cycle_filtration.json'));D=s.Poly(r*(r**3-8)*(r**3+8)*(3*r**3+8)*(r**6+64),r,domain=s.QQ_I)
def poly(terms):return B.context.from_dict({tuple(m):fmpq(c)for m,c in terms})
def decode(c):return GaussianMultivariateFraction(B,poly(c['real']),poly(c['imag']),poly(c['den']),False)
for category,items in [('points',[c for p in d['points']for c in p]),('spaces',[c for S in d['spaces'].values()for row in S for c in row]),('quotient_points',[c for p in d['quotient_points']for c in p])]:
 unknown=set()
 for x in items:
  for c in x:
   co=B.to_fraction_field(K,decode(c));pp=s.Poly(co.denom.as_expr(),r,domain=s.QQ_I)
   while pp.degree()>0:
    g=pp.gcd(D)
    if g.degree()==0:break
    pp=pp.exquo(g)
   if pp.degree()>0:unknown.add(str(pp.monic().as_expr()))
 print('REGULAR_COEFFICIENT_DENOMINATORS',category,len(items),'extras',sorted(unknown),flush=True)
