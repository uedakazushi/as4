import sys
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
source=Path('certificates/scalar_quarter_rankone_jordan_zero_complete/full_rank6_necessary.sing').read_text().replace('slimgb(I)','std(I)')
print(replay(source,'full_rank6_std_control','scalar_quarter_rankone_jordan_zero_complete','JORDAN_ZERO_FULL_QQ_NECESSITY_PASS',timeout=60),flush=True)
