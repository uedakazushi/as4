"""Assemble all flags for the one-support R0 plane net."""
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_one_point_ramified_net_complete'
deps=['scalar_quarter_one_point_remaining_net_stabilizers','scalar_quarter_one_point_ramified_net_square_flags_excluded','scalar_quarter_one_point_ramified_net_squarefree_flags_excluded']
for name in deps:assert json.loads((ROOT/'certificates'/f'{name}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,one plane restriction R0=<c²,bd,bc+d²>,including nonreduced base schemes.','conclusion':'All square-containing and all square-free flags and every lift coefficient are excluded.','full_kernel_charts':48,'dependencies':deps,'limitations':['R1 square-free flags and all-plane restriction dimensions4,5 remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full exclusion of the R0 one-support plane net')
