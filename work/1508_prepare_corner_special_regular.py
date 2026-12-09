import json
from pathlib import Path
r=json.loads(Path('work/1503_lambda3_onezero_corner_exact_filtration_report.json').read_text());keep={q:r[q]for q in('values','points','subspaces','filtration','full')};keep.update({'scope':'OnezeroF0rank-dropcorner,u1,notwholeonezeroclassification','point_cover_square':'6','sample_T':39,'sample_prime':101,'sample_i':10});Path('research_inputs/scalar_quarter_finite_three_simple_lambda3_onezero_special_candidate.json').write_text(json.dumps(keep,ensure_ascii=False,indent=2)+'\n')
