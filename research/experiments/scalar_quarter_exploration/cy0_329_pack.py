import json
from pathlib import Path
slug='scalar_quarter_two_point_third_net_ore_model_complete';out={'kernel':json.loads(Path('work/327_N3_c_000_full.json').read_text()),'pf':json.loads(Path('work/327_N3_c_000_pf.json').read_text()),'block':json.loads(Path('work/329_c000_block_cert.json').read_text())}
for kind in ['xi2','xi6','block']:out[kind+'_witness']=[[int(j)-1,int(k)-1,v]for j,k,v in(line.split('|')for line in Path('work/329_c000_'+kind+'_witness.txt').read_text().splitlines())]
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(out,indent=2)+'\n')
