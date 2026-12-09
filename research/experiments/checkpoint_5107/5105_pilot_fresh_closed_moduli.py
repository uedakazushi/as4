from pathlib import Path
import sys,json,gzip
sys.path.insert(0,str(Path('code').resolve()))
from first_I_resonant_third_closed_Punit_moduli import verify_closed_Punit_moduli
with gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree40_open_literals.json.gz','rt')as f:d=json.load(f)
r=verify_closed_Punit_moduli(Path('.'),d);Path('work/5105_pilot_fresh_closed_moduli.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
