from pathlib import Path
exec(Path('work/5216_AD_Hcubic_bounded_coefficient_span.py').read_text().split('for d in[2,4,6]:')[0])
from importlib.machinery import SourceFileLoader
recover=SourceFileLoader('span_resume_AD','work/5179_resume_polynomial_span.py').load_module().recover
d=4;sources=[];keys=[];monlist=[(a,b,c,e)for a in range(d+1)for b in range(d+1-a)for c in range(d+1-a-b)for e in range(d+1-a-b-c)]
for i,q in enumerate(source):
 for a,b,c,e in monlist:
  if(sw[i]+4*a+4*b+2*c+4*e)%6==tw:sources.append(red(q*H**a*C**b*x**c*y**e));keys.append([sourcekeys[i],a,b,c,e])
print('AD_HCUBIC_QQ_RECOVERY_READY',len(sources),time.monotonic()-st,flush=True)
cert=recover(sources,target,'work/5218_AD_Hcubic_QQ',20)
if cert:
 Path('work/5218_AD_Hcubic_QQ_identity.json').write_text(json.dumps({'status':'PASS_EXACT_QQ_AD_CONDITIONAL_P_HCUBIC_IDENTITY_MOD_GAMMA','source_keys':keys,'span_certificate':cert,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_EXACT_QQ_AD_CONDITIONAL_P_HCUBIC',time.monotonic()-st,flush=True)
else:print('AD_HCUBIC_QQ_RECOVERY_PENDING',time.monotonic()-st,flush=True)
