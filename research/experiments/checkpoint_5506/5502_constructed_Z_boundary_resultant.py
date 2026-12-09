from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));old=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));ctx=fmpq_mpoly_ctx.get(('s','h','y','t'));s,h,y,t=ctx.gens();zero=ctx.constant(0);qs=[]
for text in ref['quadrics']:
 out=zero
 for ex,co in fmpq_mpoly(text,old).to_dict().items():
  a,b,c,d,e=map(int,ex);assert b<=2;out+=co*(-2)**b*s**(a+b)*h**(c+b)*y**d*t**(e-b+2)
 qs.append(out)
R=qs[0].resultant(qs[1],0);fac=R.factor();product=ctx.constant(fac[0])
for q,m in fac[1]:product*=q**int(m)
assert product==R
report={'status':'PASS_EXACT_CONSTRUCTED_Z_BOUNDARY_RESULTANT','restricted_two_quadrics':list(map(str,qs)),'resultant':str(R),'factors':[(str(q),int(m))for q,m in fac[1]],'seconds':time.monotonic()-st};Path('work/5502_constructed_Z_boundary_resultant.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
