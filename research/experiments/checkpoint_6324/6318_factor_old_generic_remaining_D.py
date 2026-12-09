from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau','unused'));p=fmpq_mpoly(Path('work/6317_old_generic_remaining_D0.txt').read_text(),pc);print('OLD_D39_FACTOR_START',len(p),list(map(int,p.degrees())),flush=True);u,fs=p.factor();product=pc.constant(u)
for f,e in fs:product*=f**int(e)
assert product==p
out={'status':'PASS_OLD_GENERIC_D39_FACTOR_PRODUCT_EXACT_DISCOVERY_ONLY','unit':str(u),'factors':[{'polynomial':str(f),'power':int(e),'terms':len(f),'degrees':list(map(int,f.degrees()))}for f,e in fs],'seconds':time.monotonic()-st};Path('work/6318_factor_old_generic_remaining_D.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],[(r['power'],r['terms'],r['degrees'])for r in out['factors']],'seconds',out['seconds'],flush=True)
