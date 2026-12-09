from pathlib import Path
import json,gzip,time,heapq
from flint import fmpq_poly,fmpq,fmpq_mpoly_ctx,fmpq_mpoly
exec(compile(Path('work/3303_univariate_coefficient_RF.py').read_text(),'QQ_univariate_R_units','exec'))
st=time.monotonic();raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();pf=[fmpq_mpoly(p,ctx)for p in raw['pf']];P=fmpq_mpoly(raw['P'],ctx);forms=[fmpq_mpoly(p,ctx)for p in raw['forms']];keys=raw['source_keys'];nsrc=len(keys);polys=[pf[k//12]*g[k%12]for k in keys]+[P*f*f for f in forms];ds=[polynomial_coefficients(p)for p in polys];mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)};rows={i:{where[m]:v for m,v in dd.items()}for i,dd in enumerate(ds)};colrows={}
for i,row in rows.items():
 for k in row:colrows.setdefault(k,set()).add(i)
active=set(range(nsrc));versions=[0]*len(rows);heap=[(len(rows[i]),i,0)for i in active];heapq.heapify(heap);hist={i:[]for i in rows};basis=[];pivotcols=[]
print('M5_UNIT_MARKOWITZ_READY',nsrc,len(mons),'nnz',sum(map(len,rows.values())),time.monotonic()-st,flush=True)
while active:
 pool=[];best=None
 while heap:
  _,i,ver=heapq.heappop(heap)
  if i not in active or ver!=versions[i]:continue
  pool.append(i);row=rows[i]
  for k,v in row.items():
   if v.unit():
    cost=((len(row)-1)*(len(colrows[k])-1),len(row),v.n.degree()+v.d.degree(),i,k)
    if best is None or cost<best:best=cost
  if best is not None and len(pool)>=16:break
 if best is None:print('NO_UNIT_COEFFICIENT_PIVOT',len(active),flush=True);break
 _,_,_,i,k=best
 for j in pool:
  if j!=i:heapq.heappush(heap,(len(rows[j]),j,versions[j]))
 row=rows.pop(i);active.remove(i);pivot=row[k];inv=pivot.invunit();norm={kk:v.mul(inv)for kk,v in row.items()};node=len(basis);basis.append({'source_id':i,'pivot_component':k,'pivot':pivot,'history':hist.pop(i)});pivotcols.append(k)
 for kk in norm:colrows[kk].remove(i)
 for j in list(colrows[k]):
  rr=rows[j];co=rr[k];hist[j].append((node,co))
  for kk,v in norm.items():
   old=rr.get(kk,ZERO);new=old.add(co.mul(v),minus=True)
   if new:
    rr[kk]=new
    if not old:colrows.setdefault(kk,set()).add(j)
   elif old:del rr[kk];colrows[kk].remove(j)
  assert k not in rr
  if j in active:
   versions[j]+=1
   if rr:heapq.heappush(heap,(len(rr),j,versions[j]))
   else:active.remove(j)
 if len(basis)%25==0:print('M5_UNIT_PIVOTS',len(basis),'active',len(active),'nnz',sum(map(len,rows.values())),'targets',[len(rows[nsrc+j])for j in range(14)],'seconds',time.monotonic()-st,flush=True)
 if time.monotonic()-st>110:print('SOFT110_STOP',len(basis),flush=True);break
remaining=sorted(active);target_ids=list(range(nsrc,nsrc+14));kept=remaining+target_ids;record={'status':'EXACT_R_UNIT_M5_ROW_PRECONDITIONING_DISCOVERY_NOT_NECESSITY_EXHAUSTION','basis_count':len(basis),'remaining_source_count':len(remaining),'remaining_component_count':len(set(k for i in kept for k in rows[i])),'target_residual_terms':[len(rows[i])for i in target_ids],'all_target_remainders_zero':all(not rows[i]for i in target_ids),'source_keys':keys,'compact_monomials':mons,'pivot_components':pivotcols,'seconds':time.monotonic()-st};Path('work/3368_formIII_M5_unit_Markowitz.json').write_text(json.dumps(record,indent=2,default=int)+'\n');state={'basis':[{'source_id':b['source_id'],'pivot_component':b['pivot_component'],'pivot':b['pivot'].record(),'history':[(i,c.record())for i,c in b['history']]}for b in basis],'remaining_source_ids':remaining,'target_ids':target_ids,'histories':{str(i):[(j,c.record())for j,c in hist[i]]for i in kept},'rows':{str(i):{str(k):v.record()for k,v in rows[i].items()}for i in kept},'meta':record};Path('work/3368_formIII_M5_unit_Markowitz_state.json.gz').write_bytes(gzip.compress(json.dumps(state,default=int).encode()));print('M5_UNIT_MARKOWITZ_SAVED',{k:v for k,v in record.items()if k not in ['source_keys','compact_monomials','pivot_components']},time.monotonic()-st,flush=True)
