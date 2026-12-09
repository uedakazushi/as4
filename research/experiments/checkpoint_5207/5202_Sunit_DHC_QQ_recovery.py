from pathlib import Path
exec(Path('work/5197_Sunit_quintic_identity_span.py').read_text().split('for d in[2,4,6]:')[0])
from importlib.machinery import SourceFileLoader
recover=SourceFileLoader('span_resume_Sunit','work/5179_resume_polynomial_span.py').load_module().recover
d=4;sources=[];keys=[];params=[(a,b)for a in range(d+1)for b in range(d+1-a)]
for typ,pols,ws,maxd in [('Q',Q,qw,3),('Phi',Phi,phw,1)]:
 for i,q in enumerate(pols):
  for deg in range(maxd+1):
   for inds in itertools.combinations_with_replacement(range(8),deg):
    base=q;ww=ws[i]+sum(weights[k]for k in inds)
    for k in inds:base*=vs[k]
    for a,b in params:
     if(ww+2*a+4*b)%6==tw:sources.append(red(base*x**a*y**b));keys.append([typ,i,list(inds),a,b])
print('SUNIT_DHC_RECOVERY_SOURCES_READY',len(sources),time.monotonic()-st,flush=True)
cert=recover(sources,targets[0],'work/5202_Sunit_DHC_QQ',20)
if cert:
 Path('work/5202_Sunit_DHC_QQ_identity.json').write_text(json.dumps({'status':'PASS_EXACT_QQ_SUNIT_P_D_PLUS_HC_IDENTITY_MOD_GAMMA','source_keys':keys,'span_certificate':cert,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_EXACT_QQ_SUNIT_P_DHC',time.monotonic()-st,flush=True)
else:print('SUNIT_DHC_QQ_RECOVERY_PENDING',time.monotonic()-st,flush=True)
