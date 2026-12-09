import json
from pathlib import Path
name='scalar_quarter_two_point_third_net_fat_point_model_excluded';out={'kernel':json.loads(Path('work/327_N3_c_100_full.json').read_text()),'pf':json.loads(Path('work/327_N3_c_100_pf.json').read_text()),'branches':json.loads(Path('work/328_c100_branches.json').read_text()),'block':json.loads(Path('work/328_c100_block_cert.json').read_text()),'hilbert':json.loads(Path('work/328_component5_hilbert.json').read_text())}
for kind in ['global','open','closed','block']:out[kind+'_witness']=[[int(j)-1,int(k)-1,v]for j,k,v in(line.split('|')for line in Path('work/328_c100_'+kind+'_witness.txt').read_text().splitlines())]
Path('research_inputs/'+name+'_witness.json').write_text(json.dumps(out,indent=2)+'\n')
