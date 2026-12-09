import json,gzip,re
from pathlib import Path
slug='scalar_quarter_two_point_plane_pencil_excluded';cases=json.loads(Path('work/315_constant.json').read_text())
for rec in cases:
 name=rec['name'];p=Path('work/315_'+name+'_lift.log')
 if p.exists():
  lines=[q.split('|')for q in p.read_text().splitlines()if q.startswith('POWER|')];rec['targets']=[{'h':int(q[1])-1,'factor':q[2],'exponent':int(q[3])}for q in lines]
  rec['witness']=[[int(j)-1,int(k)-1,q]for j,k,q in[l.split('|',2)for l in Path('work/315_'+name+'_witness.txt').read_text().splitlines()]]
assert sum(len(r.get('targets',[]))for r in cases)==40
Path('research_inputs/'+slug+'_witness.json.gz').write_bytes(gzip.compress(json.dumps({'cases':cases},separators=(',',':')).encode(),mtime=0))
