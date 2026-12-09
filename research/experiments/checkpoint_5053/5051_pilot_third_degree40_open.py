from pathlib import Path
import sys,json,gzip,time
sys.path.insert(0,str(Path('code').resolve()))
from first_I_resonant_third_degree40_open import verify_degree40_open
root=Path('.').resolve();slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third';lit=json.load(gzip.open('research_inputs/'+slug+'_degree40_open_literals.json.gz','rt'));parent=json.load(gzip.open('research_inputs/'+slug+'_uniform_Koszul_literals.json.gz','rt'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));out=verify_degree40_open(root,lit,parent,ref);Path('work/5051_third_degree40_open_pilot_verified.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
