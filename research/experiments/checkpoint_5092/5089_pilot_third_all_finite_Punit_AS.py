from pathlib import Path
import sys,json,gzip
sys.path.insert(0,str(Path('code').resolve()))
from first_I_resonant_third_all_finite_Punit_AS import verify_all_finite_Punit
prefix='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_';parent=json.load(gzip.open(prefix+'uniform_Koszul_literals.json.gz','rt'));d40=json.load(gzip.open(prefix+'degree40_open_literals.json.gz','rt'));units=json.load(open('work/5087_third_all_boundary_Punit_graph_rank_covers.json'));out=verify_all_finite_Punit(Path('.').resolve(),parent,d40,units);Path('work/5089_third_all_finite_Punit_AS_pilot_verified.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
