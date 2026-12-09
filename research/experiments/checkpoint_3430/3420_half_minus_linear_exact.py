from pathlib import Path
import sys,json,gzip,time,math
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,fmpq_mat
st=time.monotonic();prime=1000000007
ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();sub=list(g);sub[-1]=ctx.constant(fmpq(1,2))
raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()))
pf=[fmpq_mpoly(p,ctx).compose(*sub)for p in raw['pf']];P=fmpq_mpoly(raw['P'],ctx).compose(*sub);forms=[fmpq_mpoly(p,ctx).compose(*sub)for p in raw['forms']]
extra=json.loads(Path('work/3419_half_parity_linear_targets.json').read_text());forms=[fmpq_mpoly(p,ctx)for p in extra['primitive_forms']];raw['forms_origin']=extra['origins'];keys=raw['source_keys'];target_ids=list(range(len(forms)))
polys=[pf[k//12]*g[k%12]for k in keys]+[P*forms[j]**2 for j in target_ids]
ds=[];scales=[]
for p in polys:
 dd=p.to_dict();den=math.lcm(*(int(c.denominator)for c in dd.values()));vals={m:int(c*den)for m,c in dd.items()};gg=math.gcd(*vals.values())if vals else 1;gg=gg or 1
 ds.append({m:c//gg for m,c in vals.items()});scales.append(fmpq(den,gg))
mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)};nsrc=len(keys);nt=len(target_ids)
print('READY',nsrc,len(mons),nt,time.monotonic()-st,flush=True)
A=nmod_mat(len(mons),nsrc,prime)
for j,dd in enumerate(ds[:nsrc]):
 for m,c in dd.items():A[where[m],j]=c%prime
R,rank=A.rref();pc=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 pc.append(j);j+=1
print('GF_SOURCE_RANK',rank,time.monotonic()-st,flush=True)
S=nmod_mat(rank,len(mons),prime)
for j,k in enumerate(pc):
 for m,c in ds[k].items():S[j,where[m]]=c%prime
T,rank2=S.rref();assert rank2==rank;pr=[];j=0
for i in range(rank):
 while not T[i,j]:j+=1
 pr.append(j);j+=1
component={mons[k]:i for i,k in enumerate(pr)};AA=fmpq_mat(rank,rank);BB=fmpq_mat(rank,nt)
for j,k in enumerate(pc):
 for m,c in ds[k].items():
  if m in component:AA[component[m],j]=c
for j,dd in enumerate(ds[nsrc:]):
 for m,c in dd.items():
  if m in component:BB[component[m],j]=c
print('DIXON_START',rank,nt,time.monotonic()-st,flush=True)
X=AA.solve(BB,algorithm='dixon');print('DIXON_DONE',time.monotonic()-st,flush=True)
records=[];weights=[]
for t in range(nt):
 coeff={k:X[i,t]for i,k in enumerate(pc)if X[i,t]};total={}
 for k,c in coeff.items():
  for m,v in ds[k].items():total[m]=total.get(m,fmpq(0))+c*v
 target=ds[nsrc+t];res={m:total.get(m,fmpq(0))-target.get(m,0)for m in set(total)|set(target)};bad={m:c for m,c in res.items()if c};ok=not bad
 weights.append({str(keys[k]):str(c*scales[k]/scales[nsrc+t])for k,c in coeff.items()})
 record={'target_form_index':target_ids[t],'origin':raw['forms_origin'][target_ids[t]],'full_QQ_coefficient_identity':ok,'residual_terms':len(bad),'weights':len(coeff)};records.append(record);print('FULL_CHECK',record,time.monotonic()-st,flush=True)
out={'status':'EXACT_QQ_FIXED_HALF_PLUS_SQUARE_IDENTITIES'if all(r['full_QQ_coefficient_identity']for r in records)else'NOT_PROVED','lambda':'1/2','source_indices':keys,'target_indices':target_ids,'records':records,'weights':weights,'seconds':time.monotonic()-st};Path('work/3420_half_minus_linear_exact.json.gz').write_bytes(gzip.compress(json.dumps(out,default=int).encode()));print('SAVED',out['status'],time.monotonic()-st,flush=True)
