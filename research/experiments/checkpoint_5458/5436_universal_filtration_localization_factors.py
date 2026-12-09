from pathlib import Path
import sys,json,gzip,time,functools
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq
st=time.monotonic();u,t=S.symbols('u t');ctx=fmpq_mpoly_ctx.get(('u','t'),ordering='lex');zero=ctx.constant(0)
@functools.cache
def poly(s):
 d=S.Poly(S.sympify(s),u,t,domain=S.QQ).as_dict();return ctx.from_dict({ex:fmpq(int(co.p),int(co.q))for ex,co in d.items()})
polys={}
def put(p):
 assert p
 if p.degrees()!=(0,0):polys[str(p)]=p

def denwalk(v):
 if isinstance(v,dict):
  if set(v)=={'real','imag','den'}:put(poly(v['den']))
  else:
   for w in v.values():denwalk(w)
 elif isinstance(v,list):
  for w in v:denwalk(w)
r=json.load(gzip.open('work/5435_universal_rational_surface_filtration.json.gz'));cache=json.load(gzip.open('work/5434_rational_surface_scaled_cache.json.gz'));point=json.load(open('work/5434_rational_surface_generic_point.json'));denwalk(r);denwalk(cache);denwalk(point)
for nn in r['pivot_norms']+[point['point_square']]:
 assert isinstance(nn,dict);a,b=poly(nn['real']),poly(nn['imag']);put(a*a+b*b)
print('ALL_SOURCE_POLYS_READY',len(polys),time.monotonic()-st,flush=True)
factors={}
for j,p in enumerate(polys.values()):
 for fac,mul in p.factor()[1]:
  if fac.degrees()!=(0,0):fac=fac/fac.leading_coefficient();factors[str(fac)]=fac
 if j%20==0:print('FACTOR_PROGRESS',j,'distinct',len(factors),time.monotonic()-st,flush=True)
keys=sorted(factors,key=lambda k:(sum(factors[k].degrees()),factors[k].degrees(),len(k),k));out={'status':'PASS_EXACT_GENERIC_FILTRATION_LOCALIZATION_FACTORIZATION','count':len(keys),'polynomial_count':len(polys),'factors':keys,'degrees':[list(map(int,factors[k].degrees()))for k in keys],'all_closed_cover_claimed':False,'seconds':time.monotonic()-st};Path('work/5436_universal_filtration_localization_factors.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
