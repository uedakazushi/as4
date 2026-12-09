from pathlib import Path
from flint import fmpq
import json,time,collections
r=json.load(open('work/7965_last_pivot_multiplier_dependency_probe.json'));records=r['records']
records.sort(key=lambda x:(len(x['N']),max(a+b for a,b,n in x['N']),x['source']))
start=time.monotonic();basis={};relations=[];scanned=0
for row in records:
 if time.monotonic()-start>45:break
 key=row['source'];v={(a,b):fmpq(n)for a,b,n in row['N']};co={key:fmpq(1)}
 while v:
  p=max(v,key=lambda ex:(sum(ex),ex));a=v[p]
  if p not in basis:
   basis[p]=({ex:c/a for ex,c in v.items()},{j:c/a for j,c in co.items()});break
  bv,bc=basis[p]
  for ex,c in bv.items():
   z=v.get(ex,fmpq(0))-a*c
   if z:v[ex]=z
   else:v.pop(ex,None)
  for j,c in bc.items():
   z=co.get(j,fmpq(0))-a*c
   if z:co[j]=z
   else:co.pop(j,None)
 if not v:
  assert co[key]==1
  weights={j:-c for j,c in co.items()if j!=key and c}
  # Rebuild the entire original integer polynomial over QQ before retaining.
  bykey={x['source']:x for x in records};total={}
  for j,c in weights.items():
   for a,b,n in bykey[j]['N']:total[(a,b)]=total.get((a,b),fmpq(0))+c*fmpq(n)
  total={ex:c for ex,c in total.items()if c};assert total=={(a,b):fmpq(n)for a,b,n in row['N']}
  relations.append(dict(destination=key,donors=[dict(source=j,coefficient=str(c))for j,c in weights.items()]))
 scanned+=1
out=dict(status='EXACT_QQ_NUMERATOR_DEPENDENCIES_CANDIDATES_ONLY_NO_MATRIX_OPERATION',matrix_raw_sha256=r['output_raw_sha256'],literal_trace_raw_sha256=r['literal_trace_raw_sha256'],scanned=scanned,available=len(records),basis_rank=len(basis),relations=relations,donor_count_histogram=dict(collections.Counter(len(x['donors'])for x in relations)),seconds=time.monotonic()-start)
Path('work/7966_QQ_source_multiplier_basis_probe.json').write_text(json.dumps(out,indent=2)+'\n')
print(out['status'],scanned,len(basis),len(relations),out['donor_count_histogram'],out['seconds'])
