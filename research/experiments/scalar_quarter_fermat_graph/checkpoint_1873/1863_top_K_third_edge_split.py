import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
mode=sys.argv[1];script=Path('work/1860_top_K_open.sing').read_text()
if mode=='zero':script=script.replace(';\nideal G=',',x+z*v1;\nideal G=',1)
else:script=script.replace(',u,h,t),dp;',',u,h,t,s),dp;',1).replace(';\nideal G=',',s*(x+z*v1)-1;\nideal G=',1)
script=script.replace('TOP_K_OPEN_GLOBAL_UNIT_PASS','TOP_K_THIRD_EDGE_UNIT_PASS');Path('work/1863_top_K_third_'+mode+'.sing').write_text(script);print('THIRD_EDGE_START',mode,flush=True)
r=replay(script,'third_'+mode,'scalar_quarter_three_mixed_third_edge_discovery','TOP_K_THIRD_EDGE_UNIT_PASS',timeout=180);Path('work/1863_top_K_third_'+mode+'_result.json').write_text(json.dumps(r,indent=2)+'\n');print('THIRD_EDGE_UNIT_PASS',mode,flush=True)
