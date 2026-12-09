from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();m=json.load(open('work/5943_five_marker_pencil_geometry.json'));cx=fmpq_mpoly_ctx.get(('k','tau','u'));p=fmpq_mpoly(m['rank_drop_D'],cx);c,fac=p.factor();out=[]
for f,e in fac:
 du=max(int(ex[2])for ex in f.monoms());row={'factor':str(f),'multiplicity':e,'degree_u':du};out.append(row);print('RANK_DROP_FACTOR',row if du else {'factor':str(f)[:160],'multiplicity':e,'degree_u':0},flush=True)
Path('work/5944_marker_pencil_rank_drop_factors.json').write_text(json.dumps({'status':'EXACT_FACTORIZATION_OF_GENERIC_PENCIL_RANK_DROP_ONLY','constant':str(c),'factors':out,'seconds':time.monotonic()-st},indent=2)+'\n')
