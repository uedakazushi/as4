from pathlib import Path
import json,time
from flint import fmpz_mpoly_ctx,fmpz_mpoly
s=json.load(open('work/6051_compact_GB_candidate_degree4.json'));p=s['variable_priority'];key=lambda m:(sum(m),tuple(-m[j]for j in reversed(p)));pc=fmpz_mpoly_ctx.get(('k','tau'));start=time.monotonic();records=[];union={}
for i,g in enumerate(s['generators']):
 m,t=max(g,key=lambda a:key(a[0]));c=fmpz_mpoly(t,pc);unit,factors=c.factor();product=pc.constant(unit)
 for f,e in factors:
  product*=f**e;union[str(f)]=[int(d)for d in f.degrees()]
 assert product==c
 records.append({'index':i,'leading_coefficient':str(c),'content':str(unit),'factorization':[[str(f),e]for f,e in factors]});print('LEADING_UNIT_FACTORED',i,'factors',len(factors),'union',len(union),'seconds',time.monotonic()-start,flush=True)
 Path('work/6066_double_generic_leading_unit_inventory.json').write_text(json.dumps({'status':'EXACT_LEADING_COEFFICIENT_FACTORIZATION_ONLY_NOT_ALL_CLOSED_PROOF','records':records,'distinct_factors':union,'seconds':time.monotonic()-start},indent=2)+'\n')
print('ALL41_LEADING_COEFFICIENTS_FACTORED',len(union),time.monotonic()-start,flush=True)
