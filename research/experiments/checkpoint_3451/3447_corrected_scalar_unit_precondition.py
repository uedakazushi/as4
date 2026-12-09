from pathlib import Path
import json,gzip,time
from flint import fmpq,fmpq_poly
exec(compile(Path('work/3303_univariate_coefficient_RF.py').read_text(),'exact_RF','exec'));st=time.monotonic();scalar=json.loads(gzip.decompress(Path('work/3444_primitive_fifteen_scalar_syzygies.json.gz').read_bytes()));basis=json.loads(gzip.decompress(Path('work/3363_formIII_universal_unit_Markowitz_basis.json.gz').read_bytes()))['basis_relations'];meta=json.loads(Path('work/3326_formIII_primitive_sparse_kernel.json').read_text());remaining=json.loads(Path('work/3363_formIII_universal_unit_Markowitz.json').read_text())['remaining_source_keys'];factors=[RF(fmpq_poly([fmpq(c)for c in co]))for co in json.loads(Path('work/3446_raw_to_normalized_Pf_unit_factors.json').read_text())];assert all(c.unit()for c in factors);old=[(int(r['source_key']),{int(k):decode(v).mul(factors[int(k)//12]).mul(factors[int(r['source_key'])//12].invunit())for k,v in r['weights'].items()})for r in basis];rows={};orig=[]
for record in scalar['rows']:
 for j,sg in enumerate(meta['compact_sign']):
  if sg!=record['parity']:continue
  row={12*int(k)+j:RF(fmpq_poly([fmpq(c)for c in co]))for k,co in record['weights'].items()}
  for k,relation in old:
   if k not in row:continue
   co=row.pop(k)
   for kk,v in relation.items():
    if kk==k:continue
    value=row.get(kk,ZERO).add(co.mul(v),minus=True)
    if value:row[kk]=value
    elif kk in row:del row[kk]
  assert set(row)<=set(remaining)
  if row:orig.append((record['parity'],record['row'],j));rows[len(rows)]=row
print('REDUCED_M4_MULTIPLES',len(rows),'nnz',sum(map(len,rows.values())),time.monotonic()-st,flush=True);initial={str(i):{str(k):v.record()for k,v in row.items()}for i,row in rows.items()};colrows={}
for i,row in rows.items():
 for k in row:colrows.setdefault(k,set()).add(i)
pivots=[];steps=[];out=[]
while rows:
 best=None
 for i,row in rows.items():
  for k,v in row.items():
   if not v.unit():continue
   cost=((len(row)-1)*(len(colrows[k])-1),len(row),v.n.degree()+v.d.degree(),i,k)
   if best is None or cost<best:best=cost
 if best is None:
  changed=0
  for row in rows.values():
   h=P0
   for v in row.values():h=h.gcd(v.n)
   if h.degree()>0:
    for k,v in row.items():row[k]=RF(exact(v.n,h),v.d)
    changed+=1
  if changed:continue
  print('NO_UNIT_PIVOT',len(rows),time.monotonic()-st,flush=True);break
 _,_,_,i,k=best;row=rows.pop(i);inv=row[k].invunit();norm={kk:v.mul(inv)for kk,v in row.items()};assert norm[k].n==norm[k].d;pivots.append(k);out.append({'source_key':k,'original_row':i,'weights':{str(kk):v.record()for kk,v in norm.items()}});steps.append(best)
 for kk in norm:colrows[kk].remove(i)
 for j in list(colrows[k]):
  rr=rows[j];co=rr[k]
  for kk,v in norm.items():
   was=rr.get(kk,ZERO);value=was.add(co.mul(v),minus=True)
   if value:
    rr[kk]=value
    if not was:colrows.setdefault(kk,set()).add(j)
   elif was:del rr[kk];colrows[kk].remove(j)
  assert k not in rr
  if not rr:del rows[j]
 if len(pivots)%10==0:print('EXTRA_UNIT_PIVOTS',len(pivots),'active',len(rows),'nnz',sum(map(len,rows.values())),time.monotonic()-st,flush=True)
 if time.monotonic()-st>100:print('SOFT_BUDGET_STOP',len(pivots),flush=True);break
record={'status':'EXACT_R_UNIT_ADDITIONAL_SOURCE_PRECONDITION_DISCOVERY_NEEDS_NATIVE_REPLAY','additional_R_unit_source_eliminations':len(pivots),'remaining_source_keys':[k for k in remaining if k not in set(pivots)],'active_rows':len(rows),'origins':orig,'seconds':time.monotonic()-st};Path('work/3447_corrected_scalar_unit_precondition.json').write_text(json.dumps(record,indent=2)+'\n');Path('work/3447_corrected_scalar_unit_precondition_basis.json.gz').write_bytes(gzip.compress(json.dumps({'initial_reduced_rows':initial,'basis_relations':out,'active_rows':{str(i):{str(k):v.record()for k,v in row.items()}for i,row in rows.items()},'metadata':record}).encode()));print('EXTRA_UNIT_PRECONDITION_SAVED',len(pivots),'remainingsources',len(record['remaining_source_keys']),time.monotonic()-st,flush=True)
