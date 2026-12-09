from pathlib import Path
import json,time,itertools
from functools import lru_cache
from flint import fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat
pc=fmpz_mpoly_ctx.get(('k','tau'));s=json.load(open('work/6051_compact_GB_candidate_degree4.json'));priority=s['variable_priority'];prime=1009;start=time.monotonic();raw=[{tuple(m):fmpz_mpoly(t,pc)for m,t in g}for g in s['generators']]
@lru_cache(None)
def key(m):return sum(m),tuple(-m[j]for j in reversed(priority))
LM=[max(g,key=key)for g in raw];LC=[g[lm]for g,lm in zip(raw,LM)];fac=json.load(open('work/6067_quartic_scalar_determinant.json'))['factorizations'][0]['factors'];large=fmpz_mpoly(next(f for f,e in fac if len(f)>10000),pc);chosen=None
for k in range(8,21):
 for t in range(prime):
  if int(large(k,t))%prime:continue
  if any(int(p(k,t))%prime==0 for p in LC):continue
  chosen=(k,t);break
 if chosen:break
assert chosen
k,t=chosen;print('EXTRA_SCALAR_DET_WALL_POINT',chosen,flush=True)
G=[]
for g,lm in zip(raw,LM):
 inv=pow(int(g[lm](k,t))%prime,-1,prime);G.append({m:int(p(k,t))*inv%prime for m,p in g.items()if int(p(k,t))%prime})
add=lambda a,b:tuple(x+y for x,y in zip(a,b));sub=lambda a,b:tuple(x-y for x,y in zip(a,b));div=lambda a,b:all(x<=y for x,y in zip(a,b));M4={tuple(w.count(i)for i in range(9))for w in itertools.combinations_with_replacement(range(9),4)};RED={}
for j,lm in enumerate(LM):
 for m in M4:
  if m not in RED and div(lm,m):RED[m]=j,sub(m,lm)
cases=[]
for i in range(37):
 for j in range(i):
  lc=tuple(max(a,b)for a,b in zip(LM[i],LM[j]))
  if sum(lc)!=4 or all(min(a,b)==0 for a,b in zip(LM[i],LM[j])):continue
  si,sj=sub(lc,LM[i]),sub(lc,LM[j]);f={add(m,si):c for m,c in G[i].items()}
  for m,c in G[j].items():
   at=add(m,sj);v=(f.get(at,0)-c)%prime
   if v:f[at]=v
   elif at in f:del f[at]
  track=[0]*4;steps=0;updates=0
  while f:
   mons=[m for m in f if m in RED]
   if not mons:break
   m=max(mons,key=key);q,shift=RED[m];co=f.pop(m)
   if q>=37:assert not any(shift);track[q-37]=(track[q-37]+co)%prime
   for mm,c in G[q].items():
    if mm==LM[q]:continue
    at=add(mm,shift);v=(f.get(at,0)-co*c)%prime
    if v:f[at]=v
    elif at in f:del f[at]
   steps+=1;updates+=len(G[q])-1
  assert not f,(i,j)
  cases.append({'pair':[i,j],'coefficients':track,'reductions':steps,'updates':updates})
oldpairs=json.load(open('work/6061_four_quartic_relation_selection.json'))['selected'];old=[next(r for r in cases if r['pair']==q['pair'])for q in oldpairs];assert nmod_mat([r['coefficients']for r in old],prime).rank()==3
extra=next(r for r in sorted(cases,key=lambda r:r['updates'])if nmod_mat([x['coefficients']for x in old]+[r['coefficients']],prime).rank()==4)
report={'status':'GF_EXTRA_QUARTIC_PATCH_SELECTED_NOT_CHARACTERISTIC_ZERO_PROOF','point':chosen,'prime':prime,'old_four_rank':3,'extra_relation':extra,'old_rows':old,'all_pairs':cases,'wall_polynomial':str(large),'seconds':time.monotonic()-start};Path('work/6068_extra_quartic_patch_GF.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],extra,time.monotonic()-start,flush=True)
