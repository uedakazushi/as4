from pathlib import Path
import json,gzip
p=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_all_finite_Punit_AS_rank_literals.json.gz');d=json.load(open('work/5087_third_all_boundary_Punit_graph_rank_covers.json'));assert d['status']=='PASS_ALL8_PUNIT_BOUNDARY_GRAPHS_EACH47_CORE_POSITIVE_RANKS'
with gzip.GzipFile(str(p),'wb',mtime=0)as f:f.write((json.dumps(d,indent=2)+'\n').encode())
print(p,p.stat().st_size)
