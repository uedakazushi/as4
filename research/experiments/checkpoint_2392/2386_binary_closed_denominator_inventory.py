"""Exact parameter denominator inventory; not a closed-fiber AS proof."""
from pathlib import Path
src=Path('work/2376_expand_filtered_polynomial_matrix.py').read_text();exec(compile(src[:src.index('matrix=[];right=[]')],'work/2376_denominator_setup','exec'))
common=B.polynomial_one
for col in columns+rhs:
 for c in col:common=common*(c.den//common.gcd(c.den))
def symbolic(poly):return sum(s.Rational(int(c.numerator),int(c.denominator))*t**int(m[0])for m,c in poly.to_dict().items())
expanded=symbolic(common);print('ALL_FILTERED_MATRIX_COEFFICIENT_DENOMINATORS',s.factor(expanded),flush=True)
res=json.loads(gzip.decompress(Path('work/2371_binary_two_variable_residual_witness.json.gz').read_bytes()));rc=B.polynomial_one
for identity in res['identities']:
 for meta,coeff in identity:
  for co in coeff:
   value=B(s.sympify(co,locals={'t':t}));rc=rc*(value.den//rc.gcd(value.den))
rr=symbolic(rc);print('EXACT_TWO_VARIABLE_LITERAL_COEFFICIENT_DENOMINATORS',s.factor(rr),flush=True)
record={'status':'EXACT_DENOMINATOR_INVENTORY_ONLY_NOT_CLOSED_AS_PROOF','filtered_matrix_denominator_factorization':str(s.factor(expanded)),'two_variable_literal_denominator_factorization':str(s.factor(rr)),'limitations':['Need replay literal residual after specialization and full reductions before a closed candidate-cover theorem.','No uniform closed-parameter Koszul proof from this inventory.']}
Path('work/2386_binary_closed_denominator_inventory.json').write_text(json.dumps(record,indent=2)+'\n')
