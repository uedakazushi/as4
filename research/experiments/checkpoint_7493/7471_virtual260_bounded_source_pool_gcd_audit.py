from pathlib import Path
from flint import fmpz_mpoly
import json,time,hashlib
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);start=time.monotonic();D=json.load(open('work/7462_actual_virtual_delta_squared_projection_source_row_pools.json'));rows=[]
for row in D['pools']:
 gens=[fmpz_mpoly(x['N'],ctx)for x in row['entries']];g=None
 for N in gens:g=N if g is None else g.gcd(N)
 proper=False;checks=0
 if g:
  for N in gens:q,r=divmod(N,g);assert not r;checks+=1
  if g.total_degree()>0:
   assert all(g.gcd(F).total_degree()==0 for F in sf);proper=True
 rows.append(dict(row=row['row'],source_pool_count=len(gens),unknown_numerator_gcd=str(g)if g is not None else None,common_unknown_nonunit_proves_pool_localized_ideal_proper=proper,integer_polynomial_division_checks=checks))
r=dict(status='EXACT_BOUNDED_SOURCE_POOL_COMMON_NONUNIT_GCD_AUDIT',rows=rows,nonempty_rows=sum(x['source_pool_count']>0 for x in rows),pool_ideals_proved_proper_by_unknown_gcd=sum(x['common_unknown_nonunit_proves_pool_localized_ideal_proper']for x in rows),gcd_one_rows=[x['row']for x in rows if x['unknown_numerator_gcd']=='1'],seconds=time.monotonic()-start,scope='For the saved small source pools only. A common nonconstant factor coprime to all15known SF is a nonunit in R, so that pool cannot generate any R-unit using arbitrary localized polynomial weights. Other actual source coefficients outside the pool are not covered.');Path('work/7471_virtual260_bounded_source_pool_gcd_audit.json').write_text(json.dumps(r,indent=2)+'\n');print('SMALL_POOL_GCD_AUDIT',r['nonempty_rows'],r['pool_ideals_proved_proper_by_unknown_gcd'],'gcd1rows',len(r['gcd_one_rows']),r['seconds'],flush=True)
