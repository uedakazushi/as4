import json,re
from pathlib import Path
rec=json.loads(Path('work/310_pf.json').read_text());W=[['0']*14 for _ in rec['pfaffians']]
for line in Path('work/310_witness.txt').read_text().splitlines():
 a,b,q=line.split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
rec['witness']=W;rec['powers']=[list(map(int,m))for m in re.findall(r'^POWER (\d+)\|(\d+)\|(\d+)$',Path('work/310_lift.log').read_text(),re.M)]
Path('research_inputs/scalar_quarter_three_point_full_coordinate_flag_excluded_witness.json').write_text(json.dumps(rec,indent=2)+'\n')
