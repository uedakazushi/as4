from pathlib import Path
from itertools import combinations_with_replacement
import json
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);targets=[ctx.constant(1)];powers=[[0]*15]
for length in [1,2,3]:
 for indices in combinations_with_replacement(range(15),length):
  F=ctx.constant(1);e=[0]*15
  for i in indices:F*=sf[i];e[i]+=1
  targets.append(F);powers.append(e)
Path('work/7442_expanded_known_unit_targets.json').write_text(json.dumps([str(F)for F in targets],indent=2)+'\n');Path('work/7442_expanded_known_unit_target_powers.json').write_text(json.dumps(powers,indent=2)+'\n')
s=Path('work/7432_bounded_source_row_ideal_Macaulay_search.py').read_text();s=s.replace('targets=[ctx.constant(1)]+sf;',"customtargets=len(sys.argv)>4;targets=[fmpz_mpoly(x,ctx)for x in json.load(open(sys.argv[4]))]if customtargets else[ctx.constant(1)]+sf;")
s=s.replace("rows.sort(key=", "eligible=set(json.load(open('work/7439_small_source_pool_unknown_gcd_audit.json'))['gcd_one_rows']);rows=[r for r in rows if r['row']in eligible]if poolpath=='work/7430_actual262_source_ideal_pool.json'else rows;rows.sort(key=")
s=s.replace("target_known_factor_index=None if tj==0 else tj-1", "target_known_factor_index=None if customtargets or tj==0 else tj-1,target_is_explicit_known_unit_product=customtargets")
Path('work/7442_expanded_known_unit_product_Macaulay_search.py').write_text(s)
