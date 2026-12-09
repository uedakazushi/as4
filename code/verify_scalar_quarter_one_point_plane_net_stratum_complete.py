"""Assemble complete one-point plane net coverage with explicit dependencies."""
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_one_point_plane_net_stratum_complete'
deps=['scalar_quarter_one_point_plane_nets', 'scalar_quarter_one_point_plane_pencil_excluded', 'scalar_quarter_one_point_fat_net_complete', 'scalar_quarter_one_point_curvilinear_net_complete', 'scalar_quarter_one_point_double_axis_net_complete', 'scalar_quarter_one_point_mixed_axis_net_complete', 'scalar_quarter_one_point_ramified_net_complete', 'scalar_quarter_one_point_cubic_net_complete']
for name in deps:assert json.loads((ROOT/'certificates'/f'{name}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Every finite one-point support plane restriction of dimension3, including nonreduced base schemes.','conclusion':'All six plane net lifts are excluded; hence every supporting plane restriction has dimension at least4.','dependencies':deps,'limitations':['All-plane restriction dimensions4,5, independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS:',report['conclusion'])
