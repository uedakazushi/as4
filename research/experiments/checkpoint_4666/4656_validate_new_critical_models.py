from pathlib import Path
import sys,time,json
sys.path.insert(0,'code')
from diagonal_quadratic_collision_model import construct
st=time.monotonic();out=[]
for branch,full_nil in [('quadratic',False),('h1',False),('quadratic',True)]:
 d=construct(Path.cwd(),branch,full_nil);out.append({'branch':branch,'full_nil':full_nil,'seconds':d['construction_seconds']});print('PASS_FRESH_FULL_CRITICAL_MODEL',branch,full_nil,d['construction_seconds'],flush=True)
Path('work/4656_validate_new_critical_models.json').write_text(json.dumps(out,indent=2)+'\n')
