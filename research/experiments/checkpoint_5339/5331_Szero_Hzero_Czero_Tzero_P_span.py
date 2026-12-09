from pathlib import Path
import json,sys,time
import sympy as s
sys.path.insert(0,'code')
from first_I_tzero_Szero_Hunit_exclusion import fresh_Szero_sources
from flint import fmpq_mpoly_ctx
from exact_polynomial_span_blocks import modular_members_by_blocks,certify_polynomial_span_blocks
st=time.monotonic();old,qs,ph,pp=fresh_Szero_sources('.');ctx=fmpq_mpoly_ctx.get(('D','f','j','p','w','x','y'));D,f,j,p,w,x,y=ctx.gens();z=ctx.constant(0);images=[-2*D,z,z,D,f,j,p,w,x,y];Q=[q.compose(*images)for q in qs];Phi=[q.compose(*images)for q in ph];P=pp.compose(*images);R,*g=s.ring(ctx.names(),s.QQ)
def cv(p):return R.from_dict({m:s.QQ(int(c.numerator),int(c.denominator))for m,c in p.to_dict().items()})
print('P',str(P),'Qterms',[len(q)for q in Q],flush=True)
for bound in range(3):
 sources=[];keys=[]
 for k,q in enumerate(Q):
  if not q:continue
  for n in range(5):
   for a in range(bound+1):
    for b in range(bound+1-a):sources.append(cv(q)*g[n]*g[5]**a*g[6]**b);keys.append([k,n,a,b])
 target=cv(P);mem,blocks=modular_members_by_blocks(sources,[target],65537);print('C0T0_P_SPAN',bound,bool(mem),time.monotonic()-st,flush=True)
 if mem:
  cert=certify_polynomial_span_blocks(sources,[target],max_primes=8);Path('work/5331_Szero_C0T0_P_QQ_identity.json').write_text(json.dumps({'source_keys':keys,'certificate':cert,'fresh_Q':[str(q)for q in Q],'P':str(P),'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_QQ_ORIGINAL_SZERO_H0_C0_T0_P_IDENTITY',time.monotonic()-st,flush=True);break
