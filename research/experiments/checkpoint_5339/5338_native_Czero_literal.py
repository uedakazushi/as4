from pathlib import Path
import json,gzip,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();data=json.load(open('work/5332_Szero_H0_C0_D1_0.json'));ctx=fmpq_mpoly_ctx.get(tuple(data['variables']));sources=[fmpq_mpoly(q,ctx)for q in data['sources']];weights=[];txt=Path('work/5332_Szero_H0_C0_D1_0.stdout').read_text();assert 'PASS_QQ'in txt
for line in txt.splitlines():
 if line.startswith('COEF '):
  _,idx,co=line.split(' ',2);weights.append({'source':int(idx)-1,'coefficient':co})
assert sum((sources[r['source']]*fmpq_mpoly(r['coefficient'],ctx)for r in weights),ctx.constant(0))==ctx.constant(1)
out={'variables':data['variables'],'source_polynomials':data['sources'],'identity':weights};Path('work/5338_Czero_D1_literals.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0));print('PASS_EXACT_QQ_NORMALIZED_CZERO_D1_UNIT',len(sources),len(weights),sum(len(fmpq_mpoly(r['coefficient'],ctx))for r in weights),time.monotonic()-st,flush=True)
