from pathlib import Path
import gzip,json
import sys
sys.path.insert(0,str(Path('code').resolve()))
from first_I_resonant_third_degree40_open import qqpoly
p=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree13_open_rank_literals.json.gz');d=json.load(open('work/5076_third_B14_regular_model_full_rank_covers.json'))
meta=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree40_open_literals.json.gz','rt'));g=next(qqpoly(s)for s in meta['degree40_factors']if qqpoly(s).degree()==14);d['modulus_polynomial']=str(g*2048)
with gzip.GzipFile(str(p),'wb',mtime=0)as f:f.write((json.dumps(d,indent=2)+'\n').encode())
print(p,p.stat().st_size)
