from pathlib import Path
import json,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('u','t'),ordering='lex');u,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
ref=json.load(open('work/5442_uniform_coordinate_localization_factors.json'));fs=[fmpq_mpoly(f,ctx)for f in ref['factors']]
def transform(f,inv,num,den):
 du,dt=map(int,f.degrees());out=zero
 for ex,co in f.to_dict().items():out+=co*u**(du-int(ex[0])if inv else int(ex[0]))*num**int(ex[1])*den**(dt-int(ex[1]))
 return out
models=[]
for name,inv,num,den in [('id',False,t,one),('g',False,one-t,one+t),('J',True,t+1,t-1),('gJ',True,-t,one)]:
 facts={}
 for f in fs:
  for fac,mul in transform(f,inv,num,den).factor()[1]:
   if fac.degrees()!=(0,0):fac=fac/fac.leading_coefficient();facts[str(fac)]=fac
 models.append({'name':name,'factors':list(facts)})
common=set(models[0]['factors'])
for m in models[1:]:common&=set(m['factors'])
res={'status':'PASS_EXACT_FOUR_ORBIT_DENOMINATOR_TRANSFORMS','models':models,'common_curve_factors':sorted(common),'common_finite_zero_exclusion_claimed':False,'seconds':time.monotonic()-st};Path('work/5446_main_surface_orbit_denominators.json').write_text(json.dumps(res,indent=2)+'\n');print('COMMON_CURVES',sorted(common),'COUNTS',[len(m['factors'])for m in models],time.monotonic()-st,flush=True)
