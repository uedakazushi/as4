import sys,json,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
start=time.monotonic();r=s.Symbol('r',real=True);B=GaussianMultivariateFunctionField(r);K=s.QQ_I.frac_field(r)
d=json.loads(Path('work/2663_generic_four_cycle_filtration.json').read_text())
def poly(terms):return B.context.from_dict({tuple(m):fmpq(c)for m,c in terms})
def value(c):return GaussianMultivariateFraction(B,poly(c['real']),poly(c['imag']),poly(c['den']),False)
D=s.Poly(r*(r**3-8)*(r**3+8)*(3*r**3+8)*(r**6+64),r,domain=s.QQ_I)
unknown={};norm_count=0
for category in ['edge_norms','space_norms','pivot_norms']:
 for idx,c in enumerate(d[category]):
  co=B.to_fraction_field(K,value(c));assert co;norm_count+=1
  for side,pp in [('numerator',co.numer),('denominator',co.denom)]:
   p=s.Poly(pp.as_expr(),r,domain=s.QQ_I)
   while p.degree()>0:
    g=p.gcd(D)
    if g.degree()==0:break
    p=p.exquo(g)
   if p.degree()>0:
    p=p.monic();key=str(p.as_expr());unknown.setdefault(key,[]).append([category,idx,side])
 print('NORM_INVENTORY_CATEGORY',category,len(d[category]),'unknownfactors',len(unknown),'seconds',time.monotonic()-start,flush=True)
print('UNKNOWN_NORM_FACTORS',unknown,flush=True)
Path('work/2664_filtration_unit_inventory.json').write_text(json.dumps({'checked_norms':norm_count,'allowed_open':str(D.as_expr()),'unknown':unknown,'seconds':time.monotonic()-start},indent=2)+'\n')
