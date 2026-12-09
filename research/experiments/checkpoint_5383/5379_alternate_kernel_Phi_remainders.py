from pathlib import Path
import json
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=json.load(open('work/5378_alternate_kernel_even_reduction.json'));ctx=fmpq_mpoly_ctx.get(tuple(s['variables']));t,I,B,H,y=ctx.gens();z=ctx.constant(0);unit=B*I-1;red=lambda q:divmod(q,unit)[1];K=B**4-2*B**3*y+B*B*y*y-4*B
Q=[fmpq_mpoly(q,ctx)for q in s['sources'][:30]];P=fmpq_mpoly(s['P'],ctx)
def remainder(q,n):
 out=z
 for ex,c in q.to_dict().items():
  assert ex[0]//2<=n;ee=(ex[0]%2,)+ex[1:];out+=ctx.from_dict({ee:c})*(-1)**(ex[0]//2)*K**(n-ex[0]//2)
 return red(out)
def clear(q):
 if not q:return q
 n=max(ex[1]for ex in q.monoms());out=z
 for ex,c in q.to_dict().items():ee=list(ex);ee[2]+=n-ee[1];ee[1]=0;out+=ctx.from_dict({tuple(ee):c})
 return out
for k,q in enumerate(Q[15:]):print('PHI_REMAINDER',k,clear(remainder(q,2)).factor(),flush=True)
print('P_REMAINDER',clear(remainder(P,1)).factor(),flush=True)
Path('work/5379_alternate_kernel_Phi_remainders.json').write_text(json.dumps({'variables':ctx.names(),'K':str(K),'Phi_num':[str(remainder(q,2))for q in Q[15:]],'P_num':str(remainder(P,1))},indent=2)+'\n')
