exec(open('work/5174_Szero_quintic_coefficient_identity_span.py').read().split('target=remG(vs[7]**2*P*Omega)')[0])
sys.path.insert(0,str(Path('work').resolve()))
from importlib.machinery import SourceFileLoader
recover=SourceFileLoader('span_resume','work/5179_resume_polynomial_span.py').load_module().recover
weights=[5,1,1,5,4,2,0,3,2,4];qwt=[];pwt=[]
for q in Q:
 ww={sum(a*b for a,b in zip(weights,m))%6 for m in q};assert len(ww)==1;qwt.append(next(iter(ww)))
for q in Phi:
 ww={sum(a*b for a,b in zip(weights,m))%6 for m in q};assert len(ww)==1;pwt.append(next(iter(ww)))
d=6;target=remG(vs[7]**2*P*Omega);sources=[];keys=[];monlist=[(a,b)for a in range(d+1)for b in range(d+1-a)]
for i,q in enumerate(Q):
 for jj in itertools.combinations_with_replacement(range(8),3):
  vv=vs[jj[0]]*vs[jj[1]]*vs[jj[2]];basewt=qwt[i]+sum(weights[j]for j in jj)
  for a,b in monlist:
   if(basewt+2*a+4*b)%6==3:sources.append(remG(q*vv*x**a*y**b));keys.append(['Q',i,*jj,a,b])
for i,q in enumerate(Phi):
 for j,v in enumerate(vs):
  for a,b in monlist:
   if(pwt[i]+weights[j]+2*a+4*b)%6==3:sources.append(remG(q*v*x**a*y**b));keys.append(['Phi',i,j,a,b])
print('WEIGHT3_QUINTIC_SOURCE_READY',len(sources),time.monotonic()-st,flush=True)
cert=recover(sources,target,'work/5179_quintic_QQ',16)
if cert:
 Path('work/5179_Szero_quintic_QQ_identity.json').write_text(json.dumps({'status':'PASS_EXACT_QQ_SZERO_QUINTIC_W2P_OMEGA_IDENTITY_MOD_GAMMA','degree_bound':d,'source_keys':keys,'span_certificate':cert,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_EXACT_QUINTIC_QQ_IDENTITY',time.monotonic()-st,flush=True)
else:print('QUINTIC_QQ_IDENTITY_RECOVERY_PENDING_CACHES_SAVED',time.monotonic()-st,flush=True)
