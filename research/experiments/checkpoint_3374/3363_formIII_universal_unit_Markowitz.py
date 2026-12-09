from pathlib import Path
import json,gzip,time,sys
from flint import fmpq_poly,fmpq
exec(compile(Path('work/3303_univariate_coefficient_RF.py').read_text(),'univariate_R_unit_exact_arithmetic','exec'))
st=time.monotonic();data=json.loads(gzip.decompress(Path('work/3362_formIII_universal_Pf_syzygies.json.gz').read_bytes()));initial=[r for r in data['rows']if r['parity']==1];rows={i:{int(k):RF(fmpq_poly([fmpq(c)for c in co]))for k,co in r['weights'].items()}for i,r in enumerate(initial)};colrows={}
for i,r in rows.items():
 for k in r:colrows.setdefault(k,set()).add(i)
pivots=[];basis=[];steps=[];prim=[]
def primitive_rows():
 changed=0
 for i,row in rows.items():
  h=P0
  for v in row.values():h=h.gcd(v.n)
  if h.degree()>0 and not RF(h).unit():
   rows[i]={k:RF(exact(v.n,h),v.d)for k,v in row.items()};prim.append({'after_pivots':len(pivots),'row':i,'divided_common_numerator':list(map(str,h))});changed+=1
 return changed
while rows:
 best=None
 for i,row in rows.items():
  nr=len(row)
  for k,v in row.items():
   if not v.unit():continue
   cost=((nr-1)*(len(colrows[k])-1),nr,v.n.degree()+v.d.degree(),i,k)
   if best is None or cost<best:best=cost
 if best is None:
  if primitive_rows():continue
  print('NO_R_UNIT_PIVOT_REMAINING',len(rows),len(pivots),time.monotonic()-st,flush=True);break
 _,_,_,i,k=best;row=rows.pop(i);pivot=row[k];inv=pivot.invunit();row={kk:v.mul(inv)for kk,v in row.items()};assert row[k].n==row[k].d;basis.append({'source_key':k,'original_row':i,'weights':{str(kk):v.record()for kk,v in row.items()}});steps.append({'original_row':i,'source_key':k,'pivot':pivot.record(),'markowitz_cost':best[0]});pivots.append(k)
 for kk in row:colrows[kk].remove(i)
 affected=list(colrows[k])
 for j in affected:
  rr=rows[j];c=rr[k]
  for kk,v in row.items():
   old=rr.get(kk,ZERO);new=old.add(c.mul(v),minus=True)
   if new:
    rr[kk]=new
    if not old:colrows.setdefault(kk,set()).add(j)
   elif old:del rr[kk];colrows[kk].remove(j)
  assert k not in rr
 if len(pivots)%25==0:print('UNIT_SOURCE_ELIMINATION',len(pivots),'active',len(rows),'nnz',sum(map(len,rows.values())),'maxrow',max(map(len,rows.values()),default=0),'seconds',time.monotonic()-st,flush=True)
 if time.monotonic()-st>110:print('SOFT_BUDGET_STOP',len(pivots),flush=True);break
meta=json.loads(Path('work/3326_formIII_primitive_sparse_kernel.json').read_text());allkeys=[i*12+j for i in range(495)for j in range(12)if meta['pf_parity'][i]*meta['compact_sign'][j]==1];remaining=[k for k in allkeys if k not in set(pivots)];rec={'status':'EXACT_R_UNIT_SYZYGY_SOURCE_ELIMINATION_DISCOVERY_NOT_EIGHT_PLANE_NECESSITY','input_exact_QQ_identities':1290,'eliminated_source_count':len(pivots),'remaining_source_count':len(remaining),'active_syzygy_count':len(rows),'all_pivots_units_on_lambda_pm_one_open':True,'eliminated_source_keys':pivots,'remaining_source_keys':remaining,'steps':steps,'common_numerator_divisions':prim,'seconds':time.monotonic()-st};Path('work/3363_formIII_universal_unit_Markowitz.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');Path('work/3363_formIII_universal_unit_Markowitz_basis.json.gz').write_bytes(gzip.compress(json.dumps({'basis_relations':basis,'active_rows':{str(i):{str(k):v.record()for k,v in row.items()}for i,row in rows.items()}},default=int).encode()));print('UNIT_SOURCE_ELIMINATION_SAVED',len(pivots),len(remaining),time.monotonic()-st,flush=True)
