from pathlib import Path
import json,sys,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
st=time.monotonic();old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,P=sources_from_original('.',old)
def top(poly,degree):return old.from_dict({m:a for m,a in poly.to_dict().items()if sum(m[:8])==degree})
QQ=[top(q,2)for q in src[:15]];Phi=[top(q,4)for q in src[15:30]];PP=top(P,3)
ctx=fmpq_mpoly_ctx.get(('f','D','u','I','x'));f,D,u,I,x=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);unit=u*I-1
red=lambda q:divmod(q,unit)[1]
y=D+u;w=D*y+4*I;k=4*I-2*x+u*D+u*u/2;images=[zero,one,-one,D,f,u*f/2,k*f,w,x,y]
Q=[red(q.compose(*images))for q in QQ];ph=[red(q.compose(*images))for q in Phi];P0=red(PP.compose(*images))
print('ODD_CANDIDATE_PARAMS y=D+u,j=u*f/2,w=Dy+4/u,p=(4/u-2x+uD+u²/2)f; f,u units',flush=True)
for k,q in enumerate(Q):print('Q',k,str(q),flush=True)
Path('work/5321_Szero_Hunit_odd_reduction.json').write_text(json.dumps({'variables':ctx.names(),'Q':[str(q)for q in Q],'Phi':[str(q)for q in ph],'P':str(P0),'unit':str(unit),'images':[str(p)for p in images],'seconds':time.monotonic()-st},indent=2)+'\n');print('EXACT_FRESH_REDUCTION',time.monotonic()-st,flush=True)
