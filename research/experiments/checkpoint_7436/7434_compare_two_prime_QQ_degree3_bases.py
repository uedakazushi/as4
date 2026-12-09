from pathlib import Path
from fractions import Fraction
from flint import fmpz_mpoly
import json,hashlib
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);a=json.load(open('work/7424_fifteen_point_degree3_QQ_candidates.json'));b=json.load(open('work/7424_projected269_degree3_p1000000009.json'));assert b['modular_rank']==2682 and b['modular_nullity']==8 and len(b['accepted'])==8;words=sorted(map(int,a['known_unit_row_weights']));monos=list(map(tuple,a['monomials']));expected={x['kernel_column']:list(map(Fraction,x['QQ_coefficients']))for x in a['reconstructed']}
for r in b['accepted']:
 co=[Fraction(0)]*2690
 for x in r['weights']:
  assert not any(x['coefficient_known_factor_powers']);p=fmpz_mpoly(x['coefficient_unknown_numerator'],ctx);q=Fraction(x['coefficient_q']);base=words.index(x['word'])*len(monos)
  for e,v in p.to_dict().items():co[base+monos.index(tuple(e))]=q*int(v)
 assert co==expected[r['modular_kernel_column']]
Path('work/7434_two_prime_degree3_QQ_basis_agreement.json').write_text(json.dumps(dict(status='PASS_TWO_PRIMES_SAME_EXACT_QQ_CANONICAL_EIGHT_DEGREE3_COVECTORS',primes=[1000000007,1000000009],coefficient_comparisons=8*2690,rank=2682,nullity=8,scope='Independent modular construction agrees exactly after QQ reconstruction; positive global proofs use7425 exact coefficient-domain saturation.'),indent=2)+'\n');print('PASS_TWO_PRIME_EXACT_QQ_BASIS_AGREEMENT',flush=True)
