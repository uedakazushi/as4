from pathlib import Path
import json,sys,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
st=time.monotonic();old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,P=sources_from_original('.',old)
def top(q,n):return old.from_dict({m:c for m,c in q.to_dict().items()if sum(m[:8])==n})
ctx=fmpq_mpoly_ctx.get(('I','J','h','t','f'));I,J,h,t,f=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);units=[h*I-1,t*J-1]
def red(q):
 for u in units:q=divmod(q,u)[1]
 return q
x=I+h*t;y=h+t;D=t-h;w=t*t-h*h+2*I;images=[zero,one,-one,D,f,h*f,4*f*J,w,x,y];Q=[red(top(q,2).compose(*images))for q in src[:15]];Phi=[red(top(q,4).compose(*images))for q in src[15:30]];PP=red(top(P,3).compose(*images))
for k,q in enumerate(Q):print('Q',k,str(q),flush=True)
print('P',str(PP),flush=True)
Path('work/5322_global_Szero_h_t_model.json').write_text(json.dumps({'variables':ctx.names(),'Q':[str(q)for q in Q],'Phi':[str(q)for q in Phi],'P':str(PP),'units':[str(q)for q in units],'images':[str(q)for q in images],'seconds':time.monotonic()-st},indent=2)+'\n');print('FRESH_H_T_MODEL',time.monotonic()-st,flush=True)
