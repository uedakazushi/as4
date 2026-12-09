from pathlib import Path
import sys,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original
st=time.monotonic();old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));raw,P=sources_from_original('.',old);ctx=fmpq_mpoly_ctx.get(('A','H','C','D','w','x','y'));A,H,C,D,w,x,y=ctx.gens()
def restore_top(q,degree):
 dd={}
 for m,c in q.to_dict().items():
  if sum(m[:8])!=degree or any(m[k]for k in [4,5,6]):continue
  mm=m[:4]+m[7:];dd[mm]=c
 return ctx.from_dict(dd)
Q=[restore_top(q,2)for q in raw[:15]];Phi=[restore_top(q,4)for q in raw[15:30]];PP=restore_top(P,3)
print('P_FIXED_SZERO',str(PP),flush=True)
for k,q in enumerate(Q):print('Q',k,str(q),flush=True)
Path('work/5313_global_fixed_Szero_sources.json').write_text(json.dumps({'variables':ctx.names(),'Q':[str(q)for q in Q],'Phi':[str(q)for q in Phi],'P':str(PP),'seconds':time.monotonic()-st},indent=2)+'\n')
