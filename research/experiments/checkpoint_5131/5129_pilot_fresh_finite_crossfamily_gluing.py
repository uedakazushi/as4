from pathlib import Path
import sys,json,gzip
sys.path.insert(0,str(Path('code').resolve()))
from first_I_resonant_finite_crossfamily_gluing import verify_finite_crossfamily_gluing
with gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree40_open_literals.json.gz','rt')as f:d40=json.load(f)
o=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_projective_classification_literals.json'))
r=verify_finite_crossfamily_gluing(Path('.'),d40,o);Path('work/5129_pilot_fresh_finite_crossfamily_gluing.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
