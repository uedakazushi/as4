from pathlib import Path
import sys,json,gzip
sys.path.insert(0,str(Path('code').resolve()))
from first_I_resonant_third_degree13_open import verify_degree13_open
prefix='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_';parent=json.load(gzip.open(prefix+'uniform_Koszul_literals.json.gz','rt'));d40=json.load(gzip.open(prefix+'degree40_open_literals.json.gz','rt'));units=json.load(open('work/5076_third_B14_regular_model_full_rank_covers.json'));out=verify_degree13_open(Path('.').resolve(),parent,d40,units);Path('work/5079_third_degree13_open_pilot_verified.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
