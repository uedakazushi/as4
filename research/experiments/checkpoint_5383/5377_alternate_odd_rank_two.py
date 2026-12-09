import json,itertools
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=json.load(open('work/5374_Sunit_alternate_marked_branch.json'));ctx=fmpq_mpoly_ctx.get(tuple(s['variables']));f,j,p,I,B,H,y=ctx.gens();z=ctx.constant(0);o=ctx.constant(1);r=lambda q:divmod(q,B*I-1)[1]
qs=[fmpq_mpoly(q,ctx)for q in s['sources'][:30]];idx=[0,2,4,5,6,14];M=[[q.compose(o,z,z,I,B,H,y),q.compose(z,o,z,I,B,H,y),q.compose(z,z,o,I,B,H,y)]for q in [qs[k]for k in idx]]
def clear(q):
 if not q:return q
 n=max(ex[3]for ex in q.monoms());out=z
 for ex,c in q.to_dict().items():ee=list(ex);ee[4]+=n-ee[3];ee[3]=0;out+=ctx.from_dict({tuple(ee):c})
 return out
for k in range(1,len(M)):
 a,b=M[0],M[k];v=[r(a[1]*b[2]-a[2]*b[1]),r(a[2]*b[0]-a[0]*b[2]),r(a[0]*b[1]-a[1]*b[0])]
 print('PAIR',0,idx[k],flush=True)
 for q in v:print(clear(q).factor(),flush=True)
