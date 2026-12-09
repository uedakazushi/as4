from pathlib import Path
import sys,json,gzip
sys.path.insert(0,str(Path('code').resolve()))
from first_I_resonant_third_degree37_open import verify_degree37_open
root=Path('.').resolve();prefix='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_';parent=json.load(gzip.open(prefix+'uniform_Koszul_literals.json.gz','rt'));d40=json.load(gzip.open(prefix+'degree40_open_literals.json.gz','rt'));graph=json.load(open('work/5055_third_198_complement_graph_probe.json'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));out=verify_degree37_open(root,parent,d40,graph,ref);Path('work/5056_third_degree37_open_pilot_verified.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
