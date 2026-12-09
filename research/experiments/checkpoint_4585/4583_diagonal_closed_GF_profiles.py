from pathlib import Path
import json,sys,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from discriminant_closed_fiber_minors import verify_point_profile
st=time.monotonic();D=json.load(open('work/4581_diagonal_nine_variable_sources.json'));ctx=fmpq_mpoly_ctx.get(tuple(D['context']));Q=[fmpq_mpoly(s,ctx)for s in D['Q']];F=[fmpq_mpoly(s,ctx)for s in D['Pf']];p=1000000007;out=[]
for s in ['0','1','-1','2','3','5/3','7']:
 n=fmpq(s);a=int(n.numerator)*pow(int(n.denominator),-1,p)%p;r=verify_point_profile(Q,F,9,a,p,4);r.update(n=s,prime=p,status='GF_PROFILE_DISCOVERY_ONLY_NO_CLOSED_QQ_ASSERTION');out.append(r);Path('work/4583_diagonal_closed_GF_profiles.json').write_text(json.dumps(out,indent=2)+'\n');print('GF_ONLY',s,r['dimensions'],time.monotonic()-st,flush=True)
