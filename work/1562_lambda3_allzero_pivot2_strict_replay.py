import sys,json
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_cas import replay
script=Path('work/1560_lambda3_allzero_pivot2_rankone.sing').read_text();report=replay(script,'pivot2_v2one',subdir='finite_three_simple_lambda3_allzero_elimination',marker='ALLZERO_PIVOT2_QQ_COVER_PASS',timeout=90);Path('work/1562_lambda3_allzero_pivot2_strict_replay_report.json').write_text(json.dumps(report,indent=2)+'\n');print('ALLZERO_PIVOT2_STRICT_QQ_REPLAY_PASS',flush=True)
