from pathlib import Path
import sys,json,gzip,time,functools
sys.path.insert(0,'code')
from flint import fmpq_mpoly,fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
import sympy as S
st=time.monotonic();v=S.Symbol('v');K=GaussianMultivariateFunctionField(v);F=IteratedQuadraticAlgebra(K,3);polys={}
@functools.cache
def poly(s):return fmpq_mpoly(s,K.context)
def dec(e,field):
 if field is K:return GaussianMultivariateFraction(K,poly(e['real']),poly(e['imag']),poly(e['den']),False)
 return field(dec(e[0],field.base))+field.generator*field(dec(e[1],field.base))
def put(pp):
 assert pp
 if pp.degrees()!=(0,):polys[str(pp)]=pp

def walk(e):
 if isinstance(e,dict):
  if set(e)=={'real','imag','den'}:put(poly(e['den']))
  else:
   for w in e.values():walk(w)
 elif isinstance(e,list):
  for w in e:walk(w)
r=json.load(gzip.open('work/5439_zminus_third_generic_filtration.json.gz'));cache=json.load(gzip.open('work/5437_zminus_third_scaled_cache.json.gz'));point=json.load(open('work/5437_zminus_third_generic_point.json'));walk(r);walk(cache);walk(point)
for nn in r['pivot_norms']+[point['point_square']]:
 x=full_norm(dec(nn,F));put(x.real*x.real+x.imag*x.imag)
factors={}
for pp in polys.values():
 d=pp.to_dict();degree=int(pp.degrees()[0]);q=fmpq_poly([d.get((j,),0)for j in range(degree+1)])
 for fac,mul in q.factor()[1]:
  if fac.degree()>0:fac=fac/fac.leading_coefficient();factors[str(fac)]=fac
keys=sorted(factors,key=lambda k:(factors[k].degree(),k));D=fmpq_poly([1])
for k in keys:D*=factors[k]
out={'status':'PASS_ZMINUS_THIRD_GENERIC_LOCALIZATION','factors':[list(map(str,factors[k].coeffs()))for k in keys],'factor_display':keys,'degrees':[int(factors[k].degree())for k in keys],'D_degree':int(D.degree()),'D_coefficients':list(map(str,D.coeffs())),'seconds':time.monotonic()-st};Path('work/5443_zminus_third_localization.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
