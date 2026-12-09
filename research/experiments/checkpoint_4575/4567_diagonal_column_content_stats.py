from pathlib import Path
import json,gzip,time
from flint import fmpq,fmpq_poly
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/4563_literal_witness_metadata.json.gz').read_bytes()));p=D['profiles'][1];out=[]
for key in p['source_basis_keys']+D['target_keys']:
 col=[fmpq_poly([fmpq(c)for c in cs])for cs in D['columns'][str(key)].values()];g=col[0]
 for v in col[1:]:g=g.gcd(v)
 out.append({'key':key,'max_degree':int(max(z.degree()for z in col)),'content_degree':int(g.degree()),'content':[str(c)for c in g.coeffs()]})
r={'status':'EXACT_COLUMN_CONTENT_INVENTORY','records':out,'source_degree_bound_before':sum(v['max_degree']for v in out[:-3]),'source_degree_bound_after':sum(v['max_degree']-v['content_degree']for v in out[:-3]),'seconds':time.monotonic()-st};Path('work/4567_diagonal_column_content_stats.json').write_text(json.dumps(r,indent=2)+'\n');print({k:v for k,v in r.items()if k!='records'})
