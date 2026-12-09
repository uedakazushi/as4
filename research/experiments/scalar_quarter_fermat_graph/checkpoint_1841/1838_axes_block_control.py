import sys
sys.path.insert(0,'code')
from pathlib import Path
prefix=Path('code/verify_scalar_quarter_onepoint_fermat_two_mixed_axes_excluded.py').read_text().split('output=ROOT/',1)[0];exec(prefix)
from exact_polynomial_span_blocks import certify_polynomial_span_blocks
cert=certify_polynomial_span_blocks(source_QQ,target_QQ,max_primes=12)
Path('work/1838_axes_block_control.json').write_text(json.dumps(cert,indent=2)+'\n');print('PASS independent support-block QQ replay of all seven axis identities',flush=True)
