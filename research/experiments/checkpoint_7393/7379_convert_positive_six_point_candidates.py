from pathlib import Path
from fractions import Fraction
import json
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);d=json.load(open('work/7375_degree2_raw_full_six_points.json'));assert d['modular_nullity']==7 and len(d['accepted'])==7;words=sorted(map(int,d['known_unit_row_weights']));monos=list(map(tuple,d['monomials']));accepted=[]
for a in d['accepted']:
 co={w:[Fraction(0)]*len(monos)for w in words}
 for x in a['weights']:
  assert not any(x['coefficient_known_factor_powers']);N=pol(x['coefficient_unknown_numerator']);q=Fraction(x['coefficient_q'])
  for e,v in N.to_dict().items():co[x['word']][monos.index(tuple(e))]=q*int(v)
 accepted.append(dict(kernel_column=a['modular_kernel_column'],QQ_coefficients=[str(v)for w in words for v in co[w]],exact_anchor_ZZ_verification_pending=True,all_actual_augmented_verification_pending=True))
out={k:d[k]for k in ['degree','strategy','variables','monomials','known_unit_row_weights','source_anchors']};out.update(status='SINGLE_PRIME_QQ_RECONSTRUCTED_EXACT_SOURCE_ANCHOR_POSITIVES_FULL_ACTUAL_COLUMNS_PENDING',reconstructed=accepted,input='work/7375_degree2_raw_full_six_points.json');Path('work/7379_six_point_positive_QQ_candidates.json').write_text(json.dumps(out,indent=2)+'\n');print('CANDIDATES',len(accepted),flush=True)
