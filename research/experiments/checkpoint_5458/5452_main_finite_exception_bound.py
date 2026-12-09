from pathlib import Path
import json,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('u','t'),ordering='lex');u,t=ctx.gens();z=ctx.constant(0);o=ctx.constant(1)
models=json.load(open('work/5446_main_surface_orbit_denominators.json'))['models'];allowed=json.load(open('work/5449_main_surface_allowed_factors.json'));allowedset=set(s for rows in allowed.values()for s in rows)|{'u','t','t + 1','t - 1','t^2 + 1','t^2 + 2*t - 1','t^2 - 2*t - 1'}
def tr(f,inv,num,den):
 du,dt=map(int,f.degrees());q=z
 for ex,co in f.to_dict().items():q+=co*u**(du-int(ex[0])if inv else int(ex[0]))*num**int(ex[1])*den**(dt-int(ex[1]))
 return q
for fstr in list(allowedset):
 for inv,num,den in [(False,o-t,o+t),(True,t+1,t-1),(True,-t,o)]:
  for fac,m in tr(fmpq_mpoly(fstr,ctx),inv,num,den).factor()[1]:
   if fac.degrees()!=(0,0):allowedset.add(str(fac/fac.leading_coefficient()))
badsets=[[fmpq_mpoly(s,ctx)for s in m['factors']if s not in allowedset]for m in models];print('BAD_FACTOR_COUNTS',list(map(len,badsets)),flush=True)
results=[]
def univar(q):
 assert q.degrees()[0]<=0;d=q.to_dict();return fmpq_poly([d.get((0,j),0)for j in range(int(q.degrees()[1])+1)])
for fi,f in enumerate(badsets[0]):
 if f.degrees()[0]==0:results.append({'source_factor':str(f),'vertical':True});print('VERTICAL_FACTOR',fi,str(f),flush=True);continue
 common=None;deg=[]
 for jj,bs in enumerate(badsets[1:]):
  RR=fmpq_poly([1])
  for g in bs:
   rr=f.resultant(g,0)
   if not rr:RR=fmpq_poly([]);break
   RR*=univar(rr)
  deg.append(int(RR.degree()))
  if RR:common=RR if common is None else common.gcd(RR)
  print('RESULTANT_STAGE',fi,jj,deg[-1],'gcddeg',None if common is None else int(common.degree()),time.monotonic()-st,flush=True)
 if common is not None and common:common/=common.leading_coefficient()
 factors=[]if common is None else[[list(map(str,q.coeffs())),int(m)]for q,m in common.factor()[1]]
 results.append({'source_factor':str(f),'resultant_degrees':deg,'common_t_factors':factors});print('FINITE_T_BOUND_COMPLETE',fi,[(len(q)-1,m)for q,m in factors],time.monotonic()-st,flush=True)
Path('work/5452_main_finite_exception_bound.json').write_text(json.dumps({'bad_factor_sets':[[str(f)for f in bs]for bs in badsets],'results':results,'all_closed_cover_claimed':False,'seconds':time.monotonic()-st},indent=2)+'\n')
