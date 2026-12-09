from pathlib import Path
import json
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=json.load(open('work/5374_Sunit_alternate_marked_branch.json'));old=fmpq_mpoly_ctx.get(tuple(s['variables']));ctx=fmpq_mpoly_ctx.get(('t','I','B','H','y'));t,I,B,H,y=ctx.gens();z=ctx.constant(0);unit=B*I-1;red=lambda q:divmod(q,unit)[1]
Nf=B*B*H-B*H*y+2;Nj=B**3+B*B*H-2*B*B*y-B*H*y+B*y*y-2;Np=B+2*H-y
im=[t*Nf,t*B*Nj,-2*t*B*Np,I,B,H,y];Q=[red(fmpq_mpoly(q,old).compose(*im))for q in s['sources'][:30]];P=red(fmpq_mpoly(s['P'],old).compose(*im))
def clear(q):
 if not q:return q
 n=max(ex[1]for ex in q.monoms());out=z
 for ex,c in q.to_dict().items():ee=list(ex);ee[2]+=n-ee[1];ee[1]=0;out+=ctx.from_dict({tuple(ee):c})
 return out
for k,q in enumerate(Q[:15]):print('Q',k,clear(q).factor(),flush=True)
def linear(q):
 d1={};d0={}
 for ex,c in q.to_dict().items():assert ex[0]in[0,2];ee=(0,)+ex[1:];(d1 if ex[0]else d0)[ee]=c
 return ctx.from_dict(d1),ctx.from_dict(d0)
qv=[(k,linear(q))for k,q in enumerate(Q[:15])if q];a,b=qv[0][1]
for k,(c,d)in qv[1:]:print('RESULTANT',qv[0][0],k,clear(red(a*d-b*c)).factor(),flush=True)
print('P',clear(P).factor(),flush=True)
Path('work/5378_alternate_kernel_even_reduction.json').write_text(json.dumps({'variables':ctx.names(),'sources':list(map(str,Q))+[str(unit)],'P':str(P),'N':[str(Nf),str(B*Nj),str(-2*B*Np)]},indent=2)+'\n')
