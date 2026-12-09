import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
script=Path('work/1849_primitive_0.sing').read_text();assert ',u,h),dp;' in script;assert ';\nideal G=' in script
script=script.replace(',u,h),dp;',',u,h,t),dp;',1).replace(';\nideal G=',',t*v1-1;\nideal G=',1).replace('PRIMITIVE_SCHUR_GLOBAL_UNIT_PASS','TOP_K_OPEN_GLOBAL_UNIT_PASS');Path('work/1860_top_K_open.sing').write_text(script);print('TOP_K_OPEN_UNIT_START','bytes',len(script),flush=True)
r=replay(script,'top_K_open','scalar_quarter_three_mixed_top_K_discovery','TOP_K_OPEN_GLOBAL_UNIT_PASS',timeout=240)
Path('work/1860_top_K_open_result.json').write_text(json.dumps(r,indent=2)+'\n');print('TOP_K_OPEN_GLOBAL_UNIT_PASS',flush=True)
