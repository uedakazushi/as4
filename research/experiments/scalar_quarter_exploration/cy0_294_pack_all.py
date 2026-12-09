import json
from pathlib import Path
slug='scalar_quarter_six_support_complete';p=json.load(open('work/292_ss_chart.json'));p.pop('C');factors=json.load(open('work/294_parameter_factors.json'));p['localizer']=factors['localizer'];p['cover_exponent']=int(Path('work/294_parameter_cover_exponent.txt').read_text().strip());cover=['0']*3
for line in open('work/294_parameter_cover_witness.txt'):
 a,q=line.rstrip().split('|');cover[int(a)-1]=q.replace('^','**')
p['parameter_cover_witness']=cover;p['charts']=[]
for r in factors['records']:
 d=json.load(open(r['file']));d['extra_factor']=r['extra'];d['known_multiplier']=r['known_multiplier'];p['charts'].append(d)
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(p,indent=2)+'\n')
