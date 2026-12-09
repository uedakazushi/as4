from pathlib import Path
import json,sys,time
sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();r=json.load(open('work/5528_generic_K_deformation_finite_Koszul.json'));ctx=fmpq_mpoly_ctx.get(('u','k'));u,k=ctx.gens();z=ctx.constant(0);o=ctx.constant(1);D=(k*k-2*k+2)**4*(u+1)**2-64*u*k*k*(k-1)**2*(k-2)**2
allowed={str(f/f.leading_coefficient())for p in[u,k,k-1,k-2,u-1,u+1,k*k-2,D]for f,e in p.factor()[1]}
def transform(f,inv,swap):
 du,dk=map(int,f.degrees());out=z
 for ex,co in f.to_dict().items():out+=co*u**(du-int(ex[0])if inv else int(ex[0]))*2**(int(ex[1])if swap else 0)*k**(dk-int(ex[1])if swap else int(ex[1]))
 return out
models=[]
for name,inv,swap in [('id',False,False),('J',True,False),('swap',False,True),('Jswap',True,True)]:
 facts={}
 for s in r['D_factors']:
  for f,e in transform(fmpq_mpoly(s,ctx),inv,swap).factor()[1]:
   if f.degrees()!=(0,0):f/=f.leading_coefficient();facts[str(f)]=f
 bad={s:f for s,f in facts.items()if s not in allowed};models.append({'name':name,'factors':list(facts),'bad_factors':list(bad)})
common=set.intersection(*[set(m['bad_factors'])for m in models]);print('COMMON_POSITIVE_DIMENSIONAL_OBSTRUCTIONS',sorted(common),flush=True)
for model in models:print(model['name'],len(model['factors']),len(model['bad_factors']),flush=True)
Path('work/5529_K_deformation_four_patch_factor_cover.json').write_text(json.dumps({'status':'EXACT_FOUR_PATCH_FACTOR_INVENTORY_NOT_YET_ALL_CLOSED_COVER','allowed_factors':sorted(allowed),'models':models,'common_bad_components':sorted(common),'seconds':time.monotonic()-st},indent=2)+'\n');print('DONE',time.monotonic()-st,flush=True)
