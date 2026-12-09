from pathlib import Path
import sys,gzip,json,time
sys.path.insert(0,str(Path('code').resolve()))
from first_I_resonant_third_degree2_Koszul import verify_third_uniform
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul';literals=json.load(gzip.open('research_inputs/'+slug+'_literals.json.gz','rt'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));r=verify_third_uniform(Path('.'),literals,ref);Path('work/5024_third_uniform_Koszul_722_pilot_verified.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
