from pathlib import Path
import json
assert json.load(open('work/7428_multiterm_independent_control.json'))['status'].startswith('PASS_');assert json.load(open('work/7428_exact_domain_row_codec_controls.json'))['status'].startswith('PASS_')
s=Path('work/7423_full_actual_seven_cubic_row_projection_inverse_binding.py').read_text().replace('7423_','7427_').replace('work/7382_strict_inverse_unit_row_projection','work/7426_batched_strict_unit_row_inverse').replace("'work/7383_strict_projection_inverse_controls.json'", "'work/7383_strict_projection_inverse_controls.json','work/7428_multiterm_independent_control.json','work/7428_exact_domain_row_codec_controls.json','work/7426_batched_exact_coefficient_domain_sum.hpp','work/7426_batched_strict_unit_row_inverse.cpp'")
Path('work/7427_full_actual_seven_cubic_batched_inverse_binding.py').write_text(s)
