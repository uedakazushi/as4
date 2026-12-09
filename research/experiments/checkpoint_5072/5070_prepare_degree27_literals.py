from pathlib import Path
import json,gzip
out={'g1':json.load(open('work/5065_third_g1_resolved_point_full_rank_covers.json')),'g2':json.load(open('work/5064_third_g2_resolved_point_full_rank_covers.json'))}
p=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree27_open_rank_literals.json.gz')
with gzip.GzipFile(str(p),'wb',mtime=0)as f:f.write((json.dumps(out,indent=2)+'\n').encode())
print(p,p.stat().st_size)
