"""Assemble complete one-point plane net coverage with explicit dependencies."""
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_one_point_cubic_net_complete'
deps=['scalar_quarter_one_point_cubic_net_square_flags_excluded', 'scalar_quarter_one_point_cubic_net_squarefree_flags_excluded']
for name in deps:assert json.loads((ROOT/'certificates'/f'{name}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'One-point plane net R1=<cd,bc+d²,bd+c²>,all flags and all coefficients.','conclusion':'Every R1 lift is excluded.','dependencies':deps,'limitations':['All-plane restriction dimensions4,5, independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS:',report['conclusion'])
